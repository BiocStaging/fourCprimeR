## fourCprimeR web app ----------------------------------------------------
## Run locally:  Rscript -e 'shiny::runApp("web_app", port = 7860)'
## Files in R/ (genomes.R, rois_input.R, worker.R) are sourced by Shiny.

library(shiny)
library(bslib)

cfg <- readGenomeConfig()
GENOME_LIB <- genomeLib()                 # "" unless FOURCPRIMER_GENOME_LIB
CAN_DOWNLOAD <- canDownloadGenomes(GENOME_LIB)
genomes <- genomeTable(cfg)
defaultPairs <- fourCprimeR::defaultEnzymePairs()
primer3 <- fourCprimeR::findPrimer3()

MAX_JOBS <- as.integer(Sys.getenv("FOURCPRIMER_MAX_JOBS", "2"))
MAX_ROIS <- as.integer(Sys.getenv("FOURCPRIMER_MAX_ROIS", "50"))
MAX_SECONDS <- as.numeric(Sys.getenv("FOURCPRIMER_MAX_SECONDS", "3600"))
runningJobs <- reactiveVal(0L)   # shared by all sessions of this process

## Genome downloads, shared by all sessions of this process: one at a time.
installing <- reactiveVal(NULL)   # list(id, package, proc, log, start)
lastInstall <- reactiveVal(NULL)  # list(id, ok, msg)
genomeVersion <- reactiveVal(0L)  # bumped after each install

## Drop-down choices: installed builds, plus (when downloads are possible)
## the others, marked "not downloaded".
genomeChoices <- function(tab) {
    if (!CAN_DOWNLOAD) tab <- tab[tab$available, , drop = FALSE]
    lab <- ifelse(tab$available, tab$label, sprintf("%s · not downloaded%s",
        tab$label, ifelse(is.na(tab$size_mb), "",
            sprintf(" (%g MB)", tab$size_mb))))
    setNames(tab$id, lab)
}
pickDefault <- function(tab) {
    ok <- tab$id[tab$available]
    if ("hg38" %in% ok) "hg38" else if (length(ok)) ok[1]
    else if ("hg38" %in% tab$id) "hg38" else tab$id[1]
}

numIn <- function(id, label, value, min = 0, step = 1, ...)
    numericInput(id, label, value, min = min, step = step, width = "100%", ...)

ui <- page_sidebar(
    title = "fourCprimeR · 4C-seq primer design",
    theme = bs_theme(version = 5, preset = "shiny", primary = "#2c6e9e"),
    fillable = FALSE,
    sidebar = sidebar(width = 400, open = "always",
        selectInput("genome", "Genome build", genomeChoices(genomes),
            pickDefault(genomes)),
        uiOutput("genomeHint"),
        textAreaInput("rois", "Regions of interest (viewpoints)", rows = 6,
            placeholder = paste0("name<TAB>chr:start-end[<TAB>distance]\n",
                "or BED: chr<TAB>start<TAB>end<TAB>name"),
            width = "100%"),
        fileInput("roiFile", NULL, buttonLabel = "Upload ROI / BED file",
            accept = c(".txt", ".tsv", ".bed", "text/plain"),
            width = "100%"),
        accordion(open = FALSE,
            accordion_panel("Enzyme pairs",
                checkboxGroupInput("pairs", NULL,
                    choiceNames = sprintf("%s  (RE1 %s, RE2 %s)",
                        defaultPairs$name, defaultPairs$firstCutter,
                        defaultPairs$secondCutter),
                    choiceValues = defaultPairs$name,
                    selected = defaultPairs$name),
                textAreaInput("customPairs", "Additional pairs (optional)",
                    rows = 2, placeholder = "HindIII DpnII   or   name GATC CTAG",
                    width = "100%"),
                numIn("nEnzymePairs", "Enzyme pairs to order (templates)", 2,
                    min = 1, max = 6),
                selectInput("orderPair", "Main enzyme pair",
                    c("Automatic (best ranked)" = "", defaultPairs$name),
                    width = "100%"),
                numIn("nBackup", "Backup primer pairs per ROI", 2, max = 10)),
            accordion_panel("Viewpoint & primer placement",
                radioButtons("readingPrimerAtRE1",
                    "Reading primer 3' end at the RE1 site",
                    c("Prefer" = "prefer", "Force" = "force",
                      "Free (within distance)" = "free"), inline = TRUE),
                layout_column_wrap(width = 1/2,
                    numIn("distanceTolerated", "Max distance to ROI (bp)",
                        1000, step = 100),
                    numIn("minFragWidth", "Min fragment-end width (bp)", 200,
                        step = 10),
                    numIn("distanceReading", "Reading primer to RE1 (bp)", 35),
                    numIn("distanceNonreading", "Non-reading primer to RE2 (bp)",
                        50))),
            accordion_panel("Melting temperature",
                layout_column_wrap(width = 1/3,
                    numIn("tmMin", "Min Tm", 50), numIn("tmOpt", "Opt Tm", 55),
                    numIn("tmMax", "Max Tm", 65)),
                numIn("maxTmDifference", "Max Tm difference in a pair", 5)),
            accordion_panel("Genome uniqueness",
                checkboxInput("checkSpecificity",
                    "Check 3' ends for genome-wide uniqueness", FALSE),
                p(class = "small text-muted", "Counts how often each ",
                    "primer's 3' end occurs in the primary chromosomes and ",
                    "ranks unique primer pairs first. Off by default; adds a ",
                    "genome-wide scan to every run."),
                conditionalPanel("input.checkSpecificity",
                    checkboxInput("uniqueOnly", "Keep only unique primer pairs",
                        FALSE),
                    checkboxInput("redesignNonUnique",
                        "Redesign fragment ends without a unique pair", TRUE),
                    numIn("threePrimeLength", "3'-end length checked (nt)", 18,
                        min = 10, max = 30)))),
        actionButton("run", "Design primers", class = "btn-primary w-100",
            icon = icon("play")),
        actionButton("cancel", "Cancel", class = "btn-outline-danger w-100",
            icon = icon("stop"))
    ),
    uiOutput("primer3Warning"),
    uiOutput("status"),
    uiOutput("results")
)

server <- function(input, output, session) {
    sessionDir <- file.path(tempdir(), paste0("job_", session$token))
    dir.create(sessionDir, showWarnings = FALSE, recursive = TRUE)
    job <- reactiveVal(NULL)       # list(proc, log, start, prefix, dir)
    result <- reactiveVal(NULL)
    errorMsg <- reactiveVal(NULL)
    logText <- reactiveVal("")
    shinyjsToggle <- function(running) {
        updateActionButton(session, "run", disabled = running)
        updateActionButton(session, "cancel", disabled = !running)
    }
    shinyjsToggle(FALSE)

    killJob <- function() {
        j <- isolate(job())
        if (!is.null(j)) {
            if (j$proc$is_alive()) j$proc$kill()
            runningJobs(isolate(runningJobs()) - 1L)
            job(NULL)
        }
        shinyjsToggle(FALSE)
    }
    session$onSessionEnded(function() {
        killJob()
        unlink(sessionDir, recursive = TRUE)
    })

    ## Live genome status (re-read after every install).
    gtab <- reactive({
        genomeVersion()
        genomeTable(cfg)
    })
    observeEvent(genomeVersion(), ignoreInit = TRUE, {
        updateSelectInput(session, "genome", choices = genomeChoices(gtab()),
            selected = input$genome)
    })
    ## A genome can also appear because another app process sharing the
    ## genome folder (another user's ShinyProxy container) installed it.
    observe({
        if (!CAN_DOWNLOAD) return()
        invalidateLater(5000)
        avail <- vapply(genomes$package, isInstalled, TRUE)
        if (!identical(unname(avail), unname(isolate(gtab()$available))))
            genomeVersion(isolate(genomeVersion()) + 1L)
    })

    output$primer3Warning <- renderUI({
        tab <- gtab()
        noGenome <- if (!any(tab$available)) {
            if (CAN_DOWNLOAD) div(class = "alert alert-info",
                strong("No genome downloaded yet. "), "Choose a genome build ",
                "and click its ", em("Download"), " button. This is needed once ",
                "per build: genomes are kept in ", code(GENOME_LIB),
                " (a Docker volume) for later runs.")
            else div(class = "alert alert-danger",
                strong("No genome installed. "), "None of the BSgenome ",
                "packages in genomes.yaml is installed on this server: ",
                paste(tab$package, collapse = ", "), ".")
        }
        if (nzchar(primer3)) return(noGenome)
        tagList(noGenome, div(class = "alert alert-danger",
            strong("Primer3 not found. "),
            "primer3_core is not on the PATH of this server, so primers ",
            "cannot be designed. Install Primer3 (apt-get install primer3, ",
            "brew install primer3) or set the PRIMER3_CORE environment ",
            "variable to its path, then restart the app."))
    })

    output$genomeHint <- renderUI({
        req(input$genome)
        tab <- gtab()
        g <- tab[tab$id == input$genome, ]
        req(nrow(g) == 1)
        ins <- installing()
        last <- lastInstall()
        lastMsg <- if (!is.null(last) && identical(last$id, g$id) && !last$ok)
            div(class = "alert alert-danger small p-2 mb-2",
                style = "white-space: pre-wrap", strong("Download failed: "),
                last$msg)
        if (!g$available) {
            if (!CAN_DOWNLOAD) return(div(class = "alert alert-danger small p-2",
                g$package, " is not installed on this server."))
            other <- if (is.null(ins) || !identical(ins$id, g$id))
                installLockStatus(GENOME_LIB, g$package)
            if (!is.null(other)) {
                invalidateLater(3000)
                el <- as.numeric(difftime(Sys.time(), other$started,
                    units = "mins"))
                return(div(class = "alert alert-info small p-2 mb-2",
                    span(class = "spinner-border spinner-border-sm me-2"),
                    sprintf(paste("%s is being downloaded by another user",
                        "of this server (started %s). It can be used as soon",
                        "as that download is done."), g$id,
                        if (is.na(el) || el < 1) "just now"
                        else sprintf("%.0f min ago", el))))
            }
            if (!is.null(ins)) {
                invalidateLater(1000)
                el <- as.numeric(difftime(Sys.time(), ins$start, units = "secs"))
                lines <- if (file.exists(ins$log))
                    readLines(ins$log, warn = FALSE) else character(0)
                steps <- sub("^\\[step\\] ", "",
                    grep("^\\[step\\]", lines, value = TRUE))
                return(div(class = "alert alert-info small p-2 mb-2",
                    span(class = "spinner-border spinner-border-sm me-2"),
                    if (identical(ins$id, g$id))
                        sprintf("Downloading %s · %d:%02d", ins$package,
                            el %/% 60, round(el %% 60))
                    else sprintf(paste("Another genome (%s) is being",
                        "downloaded; %s can be downloaded when it is done."),
                        ins$id, g$id),
                    if (identical(ins$id, g$id) && length(steps))
                        div(class = "text-muted mt-1", tail(steps, 1))))
            }
            free <- freeSpaceMB(GENOME_LIB)
            return(tagList(lastMsg, div(class = "alert alert-warning small p-2 mb-2",
                strong(g$id, " is not downloaded yet. "),
                sprintf(paste("Download %s from Bioconductor (%s MB",
                    "installed) once; it is kept in %s for later runs."),
                    g$package, sprintf("%g", g$size_mb), GENOME_LIB),
                if (!is.na(free)) sprintf(" Free disk space: %.1f GB.",
                    free / 1024),
                actionButton("downloadGenome", paste("Download", g$id),
                    icon = icon("download"),
                    class = "btn-warning btn-sm w-100 mt-2"))))
        }
        tagList(div(class = "small text-muted mb-2",
            "Coordinate format for this build: ", code(g$example),
            " · ", code(g$package)),
            if (nrow(exampleROIs(cfg, input$genome)))
                actionButton("example", paste("Load example ROIs for",
                    input$genome), class = "btn-outline-secondary btn-sm w-100 mb-2"))
    })

    ## Start a genome download (one at a time per app process; the lock in
    ## installGenome() also stops two processes installing the same build).
    observeEvent(input$downloadGenome, {
        if (!CAN_DOWNLOAD || !is.null(installing())) return()
        g <- genomes[genomes$id == input$genome, ]
        if (nrow(g) != 1 || isInstalled(g$package) ||
                !is.null(installLockStatus(GENOME_LIB, g$package))) {
            genomeVersion(genomeVersion() + 1L)
            return()
        }
        lastInstall(NULL)
        log <- file.path(tempdir(), paste0("install_", g$id, ".log"))
        proc <- callr::r_bg(installGenome,
            args = list(pkg = g$package, lib = GENOME_LIB, sizeMB = g$size_mb,
                staleAfter = INSTALL_LOCK_STALE),
            stdout = log, stderr = "2>&1", supervise = TRUE, package = FALSE)
        installing(list(id = g$id, package = g$package, proc = proc,
            log = log, start = Sys.time()))
    })

    ## Poll the download (whichever session sees it finish records it).
    observe({
        ins <- installing()
        if (is.null(ins)) return()
        invalidateLater(1000)
        if (ins$proc$is_alive()) return()
        isolate({
            if (!identical(installing(), ins)) return()
            out <- tryCatch(ins$proc$get_result(), error = function(e) e)
            ok <- !inherits(out, "error") && isInstalled(ins$package)
            msg <- if (inherits(out, "error"))
                conditionMessage(if (!is.null(out$parent)) out$parent else out)
            else if (!ok) "The package did not install; see the server log."
            if (!ok && file.exists(ins$log)) message(paste(
                readLines(ins$log, warn = FALSE), collapse = "\n"))
            installing(NULL)
            lastInstall(list(id = ins$id, ok = ok, msg = msg))
            genomeVersion(genomeVersion() + 1L)
        })
    })

    observeEvent(input$example, {
        ex <- exampleROIs(cfg, input$genome)
        updateTextAreaInput(session, "rois", value =
            paste(ex$ROI_name, ex$coordinates, sep = "\t", collapse = "\n"))
    })

    observeEvent(input$roiFile, {
        f <- input$roiFile$datapath
        txt <- tryCatch(readLines(f, warn = FALSE, n = 10000),
            error = function(e) character(0))
        updateTextAreaInput(session, "rois", value = paste(txt, collapse = "\n"))
    })

    observeEvent(input$run, {
        errorMsg(NULL); result(NULL); logText("")
        if (!nzchar(primer3)) {
            errorMsg("Primer3 (primer3_core) is not installed on this server.")
            return()
        }
        if (!is.null(job())) return()
        g <- genomes[genomes$id == input$genome, ]
        if (nrow(g) != 1 || !isInstalled(g$package)) {
            errorMsg(paste0("The ", input$genome, " genome is not ",
                if (CAN_DOWNLOAD) paste0("downloaded yet. Click 'Download ", input$genome, "' under the genome build first.")
                else paste0("installed on this server (package ", g$package, ").")))
            return()
        }
        if (runningJobs() >= MAX_JOBS) {
            errorMsg(paste0("The server is busy (", runningJobs(),
                " designs running). Please try again in a few minutes."))
            return()
        }
        prep <- tryCatch({
            rois <- parseROIText(input$rois, MAX_ROIS)
            fourCprimeR::prepareROIs(rois, input$distanceTolerated)
            pairs <- defaultPairs[defaultPairs$name %in% input$pairs, ]
            custom <- parseEnzymeText(input$customPairs)
            if (!is.null(custom)) pairs <- rbind(pairs, custom)
            if (!nrow(pairs)) stop("Select at least one enzyme pair.")
            if (anyDuplicated(pairs$name))
                stop("Enzyme pair names must be unique.")
            tm <- c(input$tmMin, input$tmOpt, input$tmMax)
            if (any(is.na(tm)) || is.unsorted(tm))
                stop("Tm values must satisfy min <= optimal <= max.")
            nums <- c(input$distanceTolerated, input$minFragWidth,
                input$distanceReading, input$distanceNonreading,
                input$maxTmDifference, input$nEnzymePairs, input$nBackup,
                input$threePrimeLength)
            if (any(is.na(nums)) || any(nums < 0))
                stop("Numeric settings must be non-negative numbers.")
            orderPair <- if (nzchar(input$orderPair)) input$orderPair
            if (!is.null(orderPair) && !orderPair %in% pairs$name)
                stop("The main enzyme pair '", orderPair,
                    "' is not among the selected pairs.")
            params <- list(distanceTolerated = input$distanceTolerated,
                minFragWidth = input$minFragWidth,
                distanceReading = input$distanceReading,
                distanceNonreading = input$distanceNonreading,
                tmRange = tm, maxTmDifference = input$maxTmDifference,
                readingPrimerAtRE1 = input$readingPrimerAtRE1,
                checkSpecificity = input$checkSpecificity,
                threePrimeLength = input$threePrimeLength,
                uniqueOnly = input$checkSpecificity && input$uniqueOnly,
                redesignNonUnique = input$redesignNonUnique,
                enzymePair = orderPair, nBackup = input$nBackup,
                nEnzymePairs = max(1, input$nEnzymePairs))
            list(rois = rois, pairs = pairs, params = params,
                genome = genomeSpec(cfg, input$genome))
        }, error = function(e) {
            errorMsg(conditionMessage(e)); NULL
        })
        if (is.null(prep)) return()

        prefix <- paste0("4Cseq_primers_", input$genome, "_",
            format(Sys.time(), "%Y-%m-%d_%H%M%S"))
        outDir <- file.path(sessionDir, prefix)
        log <- file.path(sessionDir, paste0(prefix, ".log"))
        proc <- callr::r_bg(runDesignJob,
            args = list(rois = prep$rois, genome = prep$genome,
                enzymePairs = prep$pairs, params = prep$params,
                outDir = outDir, prefix = prefix),
            stdout = log, stderr = "2>&1", supervise = TRUE,
            package = FALSE)
        runningJobs(runningJobs() + 1L)
        job(list(proc = proc, log = log, start = Sys.time(), prefix = prefix,
            genome = input$genome))
        shinyjsToggle(TRUE)
    })

    observeEvent(input$cancel, {
        if (!is.null(job())) {
            killJob()
            errorMsg("Run cancelled.")
        }
    })

    ## Poll the background job.
    observe({
        j <- job()
        if (is.null(j)) return()
        invalidateLater(1000)
        if (file.exists(j$log))
            logText(paste(tail(readLines(j$log, warn = FALSE), 200),
                collapse = "\n"))
        elapsed <- as.numeric(difftime(Sys.time(), j$start, units = "secs"))
        if (j$proc$is_alive()) {
            if (elapsed > MAX_SECONDS) {
                killJob()
                errorMsg(sprintf("The run took longer than %.0f minutes and was stopped.",
                    MAX_SECONDS / 60))
            }
            return()
        }
        out <- tryCatch(j$proc$get_result(), error = function(e) e)
        runningJobs(runningJobs() - 1L)
        job(NULL)
        shinyjsToggle(FALSE)
        if (inherits(out, "error")) {
            msg <- conditionMessage(if (!is.null(out$parent)) out$parent else out)
            if (grepl("cannot allocate|memory|killed", msg, ignore.case = TRUE))
                msg <- paste(msg, "(the server may have run out of memory)")
            errorMsg(msg)
        } else {
            out$genome <- j$genome
            out$elapsed <- elapsed
            result(out)
        }
    })

    output$status <- renderUI({
        j <- job()
        err <- errorMsg()
        if (!is.null(j)) {
            invalidateLater(1000)
            el <- as.numeric(difftime(Sys.time(), j$start, units = "secs"))
            steps <- strsplit(logText(), "\n")[[1]]
            steps <- sub("^\\[step\\] ", "", steps[nzchar(trimws(steps))])
            card(card_header(class = "bg-primary-subtle",
                    span(class = "spinner-border spinner-border-sm me-2"),
                    sprintf("Running on %s · %d:%02d elapsed", j$genome,
                        el %/% 60, round(el %% 60))),
                p(class = "mb-1", strong(if (length(steps)) tail(steps, 1)
                    else "Starting...")),
                tags$pre(class = "small", style = "max-height: 220px; overflow:auto",
                    logText()))
        } else if (!is.null(err)) {
            div(class = "alert alert-danger", style = "white-space: pre-wrap",
                strong("Error: "), err)
        } else if (is.null(result())) {
            card(card_header("How to use"), markdown(paste0(
                "1. Choose a genome build and enter one region of interest ",
                "(ROI) per line: `name<TAB>chr:start-end` (optionally a third ",
                "column with the distance in bp in which the viewpoint may lie),",
                " or a BED file (`chr start end name`).\n",
                "2. Click **Design primers**. For every enzyme pair the region ",
                "around each ROI is digested in silico, Primer3 designs reading",
                " and non-reading primers with Illumina adapter tails, and the ",
                "primers' 3' ends are checked for uniqueness in the genome.\n",
                "3. The enzyme pair that covers the most ROIs is chosen, plus a",
                " second-choice pair (a separate 4C template); download the ",
                "ready-to-order oligo sheet.")))
        }
    })

    output$results <- renderUI({
        r <- result()
        if (is.null(r)) return(NULL)
        res <- r$result
        sel <- r$selection
        noPrimers <- nrow(res$primers) == 0
        navset_card_tab(
            title = sprintf("Results · %s · %d ROI(s)", r$genome,
                length(res$rois)),
            nav_panel("Summary",
                if (noPrimers) div(class = "alert alert-warning",
                    "No primers were found for any ROI. Try a larger distance ",
                    "to the ROI, more enzyme pairs or relaxed Tm settings.")
                else tagList(
                    p(strong("Chosen enzyme pair: "), sel$enzymePair,
                        sprintf(" (RE1 %s, RE2 %s)", sel$firstCutter,
                            sel$secondCutter),
                        if (length(sel$additional)) tagList(br(),
                            strong("Further pair(s) to order: "),
                            paste(vapply(sel$additional, `[[`, "",
                                "enzymePair"), collapse = ", "))),
                    p(strong("Enzyme pairs that work for all ROIs: "),
                        if (length(res$sharedEnzymePairs))
                            paste(res$sharedEnzymePairs, collapse = ", ")
                        else "none"),
                    if (length(sel$uncovered)) div(class = "alert alert-warning",
                        "Not covered by ", sel$enzymePair, ": ",
                        paste(sel$uncovered, collapse = ", ")),
                    h6("Enzyme pair ranking"),
                    tableOutput("ranking")),
                h6("ROIs (rows) × enzyme pairs (columns): primers found"),
                tableOutput("pairSummary")),
            nav_panel("Primers to order",
                p(class = "small text-muted", "The order sheet (also in ",
                    "the .tsv download); full oligos include the adapter tails."),
                div(style = "overflow-x:auto", tableOutput("orderSheet"))),
            nav_panel("Ordering notes",
                tags$pre(style = "max-height: 600px; overflow:auto; font-size: 12px",
                    textOutput("orderingText"))),
            nav_panel("Downloads",
                p("All files from this run:"),
                downloadButton("dlZip", "All results (.zip)",
                    class = "btn-primary mb-2"), br(),
                if (!noPrimers) tagList(
                    downloadButton("dlTxt", "Ordering notes (.txt)",
                        class = "btn-outline-primary btn-sm mb-1"),
                    downloadButton("dlTsv", "Order sheet (.tsv)",
                        class = "btn-outline-primary btn-sm mb-1"), br()),
                downloadButton("dlPrimerBed", "Primer locations (.bed)",
                    class = "btn-outline-secondary btn-sm mb-1"),
                downloadButton("dlFragBed", "Fragment ends (.bed)",
                    class = "btn-outline-secondary btn-sm mb-1"),
                downloadButton("dlRds", "Full R result (.rds)",
                    class = "btn-outline-secondary btn-sm mb-1"),
                p(class = "small text-muted mt-2",
                    "Load the .rds in R with readRDS(); it is the list ",
                    "returned by fourCprimeR::design4CPrimers().")),
            nav_panel("Log", tags$pre(class = "small",
                style = "max-height: 600px; overflow:auto", isolate(logText())))
        )
    })

    output$pairSummary <- renderTable({
        s <- result()$result$enzymePairSummary
        s[] <- lapply(s, function(x) ifelse(x, "✓", ""))
        s
    }, rownames = TRUE, align = "c", striped = TRUE, spacing = "xs")
    output$ranking <- renderTable(result()$selection$ranking,
        striped = TRUE, spacing = "xs", digits = 0)
    output$orderSheet <- renderTable({
        f <- result()$files[["orderingTable"]]
        read.delim(f, check.names = FALSE)
    }, striped = TRUE, spacing = "xs")
    output$orderingText <- renderText({
        f <- result()$files[["orderingText"]]
        if (is.null(f)) "" else paste(readLines(f), collapse = "\n")
    })

    dl <- function(key) downloadHandler(
        filename = function() basename(result()$files[[key]]),
        content = function(file) file.copy(result()$files[[key]], file))
    output$dlZip <- dl("zip")
    output$dlTxt <- dl("orderingText")
    output$dlTsv <- dl("orderingTable")
    output$dlPrimerBed <- dl("primerBed")
    output$dlFragBed <- dl("fragmentBed")
    output$dlRds <- dl("rds")
}

shinyApp(ui, server)
