## Genome configuration ---------------------------------------------------

readGenomeConfig <- function(file = genomeConfigFile()) {
    cfg <- yaml::read_yaml(file)
    for (g in cfg$genomes) {
        if (is.null(g$id) || is.null(g$label) || is.null(g$package))
            stop("every entry in ", file, " needs id, label and package")
    }
    cfg
}

genomeConfigFile <- function() {
    f <- Sys.getenv("FOURCPRIMER_GENOMES", "genomes.yaml")
    if (!file.exists(f)) stop("genome config not found: ", f)
    f
}

isInstalled <- function(pkg) nzchar(system.file(package = pkg))

## Data frame of all configured builds with an `available` column.
genomeTable <- function(cfg) {
    gs <- cfg$genomes
    tab <- data.frame(
        id = vapply(gs, `[[`, "", "id"),
        label = vapply(gs, `[[`, "", "label"),
        package = vapply(gs, `[[`, "", "package"),
        size_mb = vapply(gs, function(g) as.numeric(g$size_mb %||% NA), 0),
        example = vapply(gs, function(g) {
            ex <- g$examples
            if (length(ex)) ex[[1]]$coordinates else "chr1:1,000,000"
        }, ""),
        stringsAsFactors = FALSE)
    tab$available <- vapply(tab$package, isInstalled, TRUE)
    tab
}

## Example ROIs of a build (data.frame ROI_name, coordinates; may be empty).
exampleROIs <- function(cfg, id) {
    hit <- Filter(function(g) identical(g$id, id), cfg$genomes)
    ex <- if (length(hit)) hit[[1]]$examples
    data.frame(ROI_name = vapply(ex, `[[`, "", "name"),
        coordinates = vapply(ex, `[[`, "", "coordinates"))
}

## The argument handed to fourCprimeR::resolveGenome() in the worker.
genomeSpec <- function(cfg, id) {
    hit <- Filter(function(g) identical(g$id, id), cfg$genomes)
    if (!length(hit)) stop("unknown genome '", id, "'")
    list(id = id, package = hit[[1]]$package)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

## On-demand genome downloads --------------------------------------------
##
## FOURCPRIMER_GENOME_LIB names a writable R library (in the Docker image:
## /genomes, a volume). When it is set and writable, the app offers every
## configured build and installs a missing BSgenome package there from
## Bioconductor on request. The library is put first on .libPaths(), so
## installed genomes are found by this process and by the design workers.

genomeLib <- function() {
    lib <- Sys.getenv("FOURCPRIMER_GENOME_LIB", "")
    if (!nzchar(lib)) return("")
    dir.create(lib, showWarnings = FALSE, recursive = TRUE)
    lib <- normalizePath(lib, mustWork = FALSE)
    if (dir.exists(lib) && !lib %in% normalizePath(.libPaths()))
        .libPaths(c(lib, .libPaths()))
    lib
}

canDownloadGenomes <- function(lib = genomeLib())
    nzchar(lib) && dir.exists(lib) && file.access(lib, 2) == 0 &&
    requireNamespace("BiocManager", quietly = TRUE)

## Free space (MB) on the file system holding `path`; NA if unknown.
freeSpaceMB <- function(path) {
    out <- tryCatch(suppressWarnings(system2("df", c("-Pk", shQuote(path)),
        stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
    if (length(out) < 2) return(NA_real_)
    f <- strsplit(trimws(out[length(out)]), "[[:space:]]+")[[1]]
    if (length(f) < 4) return(NA_real_)
    suppressWarnings(as.numeric(f[4]) / 1024)
}

## Install one BSgenome package into `lib`. Self-contained, so it can run in
## a callr background process (prints "[step]" progress lines). Returns the
## installed version; stops with a readable message on failure.
installGenome <- function(pkg, lib, sizeMB = NA) {
    step <- function(...) message("[step] ", ...)
    if (!dir.exists(lib) || file.access(lib, 2) != 0)
        stop("The genome folder ", lib, " is missing or not writable.")
    out <- tryCatch(suppressWarnings(system2("df", c("-Pk", shQuote(lib)),
        stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
    freeMB <- if (length(out) >= 2) suppressWarnings(as.numeric(strsplit(
        trimws(out[length(out)]), "[[:space:]]+")[[1]][4]) / 1024) else NA
    ## the download (compressed) and the unpacked package exist side by side
    if (!is.na(sizeMB) && !is.na(freeMB) && freeMB < 1.5 * sizeMB + 100)
        stop(sprintf(paste0("Not enough disk space to install %s: it needs ",
            "about %.0f MB, but only %.0f MB is free. Free some space (in ",
            "Docker Desktop, raise the disk image size or run ",
            "'docker system prune'), then try again."), pkg, 1.5 * sizeMB,
            freeMB))
    options(timeout = max(3600, getOption("timeout")),
        BiocManager.check_repositories = FALSE)
    .libPaths(c(lib, .libPaths()))
    step("Downloading ", pkg, " from Bioconductor",
        if (!is.na(sizeMB)) sprintf(" (about %.0f MB installed)", sizeMB),
        " ...")
    warns <- character(0)
    withCallingHandlers(
        BiocManager::install(pkg, lib = lib, update = FALSE, ask = FALSE,
            force = TRUE),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    ok <- nzchar(system.file(package = pkg, lib.loc = lib))
    if (!ok) {
        detail <- paste(unique(warns), collapse = "\n")
        short <- unique(warns)
        short <- paste(c(head(short, 3), if (length(short) > 3)
            "(more in the log)"), collapse = "\n")
        hint <- if (grepl("cannot open URL|download|resolve|connect|timed? ?out",
                detail, ignore.case = TRUE))
            "Check that this computer (or the Docker container) can reach the internet (bioconductor.org)."
        else if (grepl("No space|ENOSPC|write error", detail, ignore.case = TRUE))
            "The disk is full."
        else "See the log for details."
        if (nzchar(detail)) message(detail)   # full detail in the log
        stop("Installing ", pkg, " failed. ", hint,
            if (nzchar(short)) paste0("\n", short))
    }
    step("Checking ", pkg, " ...")
    bs <- suppressPackageStartupMessages(BSgenome::getBSgenome(pkg))
    n <- length(Seqinfo::seqlengths(bs))
    v <- as.character(utils::packageVersion(pkg, lib.loc = lib))
    step("Installed ", pkg, " ", v, " (", n, " sequences)")
    v
}
