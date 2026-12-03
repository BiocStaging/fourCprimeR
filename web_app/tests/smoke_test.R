## Smoke test for the fourCprimeR web-app image (or a local install).
##
##   Rscript smoke_test.R [app dir]        # app dir default: /srv/fourcprimer
##
## Checks that Primer3 runs and that every installed genome package in
## genomes.yaml loads. If ce11 is not installed and FOURCPRIMER_GENOME_LIB is
## a writable library (the slim Docker image), it downloads ce11 there (24 MB)
## the same way the app's "Download genome" button does. Then a complete
## design with the genome uniqueness check must work on the ce11 example ROIs
## (C. elegans: small genome, so the scan is quick), and, if hg38 is
## installed, on one hg38 example ROI with the check off. Exits with status 1
## on failure.

args <- commandArgs(TRUE)
app <- if (length(args)) args[1] else "/srv/fourcprimer"
for (f in list.files(file.path(app, "R"), full.names = TRUE)) source(f)
cfg <- readGenomeConfig(file.path(app, "genomes.yaml"))

failures <- character(0)
check <- function(label, expr) {
    ok <- tryCatch(isTRUE(expr), error = function(e) {
        message("  error: ", conditionMessage(e)); FALSE
    })
    cat(sprintf("[%s] %s\n", if (ok) "ok" else "FAIL", label))
    if (!ok) failures <<- c(failures, label)
    invisible(ok)
}

cat("R:", R.version.string, "| platform:", R.version$platform, "\n")
cat("fourCprimeR:", as.character(packageVersion("fourCprimeR")), "\n")

appPkgs <- c("shiny", "bslib", "sass", "fs", "httpuv", "callr", "processx",
    "yaml", "BiocManager")
for (p in appPkgs)
    check(paste("app package loads:", p),
        !inherits(try(loadNamespace(p), silent = TRUE), "try-error"))

p3 <- fourCprimeR::findPrimer3()
check("Primer3 found", nzchar(p3))
if (nzchar(p3)) {
    about <- system2(p3, "--about", stdout = TRUE, stderr = TRUE)
    cat("  ", about[1], "\n")
    v <- regmatches(about[1], regexpr("[0-9]+\\.[0-9]+\\.[0-9]+", about[1]))
    check("Primer3 version >= 2.5.0",
        length(v) == 1 && package_version(v) >= "2.5.0")
}

lib <- genomeLib()
cat("genome library:", if (nzchar(lib)) lib else "(none)",
    "| downloads possible:", canDownloadGenomes(lib), "\n")
ids <- vapply(cfg$genomes, `[[`, "", "id")
if ("ce11" %in% ids && !isInstalled(genomeSpec(cfg, "ce11")$package) &&
    canDownloadGenomes(lib)) {
    ce <- cfg$genomes[[match("ce11", ids)]]
    check("on-demand download of ce11 into the genome library", {
        installGenome(ce$package, lib, ce$size_mb)
        isInstalled(ce$package)
    })
}

for (g in cfg$genomes) {
    if (!isInstalled(g$package)) {
        cat(sprintf("[--] genome not installed: %s\n", g$package))
        next
    }
    check(paste("genome package loads:", g$package), {
        bs <- suppressPackageStartupMessages(
            BSgenome::getBSgenome(g$package))
        sl <- Seqinfo::seqlengths(bs)
        ex <- exampleROIs(cfg, g$id)
        chr <- sub(":.*", "", ex$coordinates)
        length(sl) > 0 && all(chr %in% names(sl))
    })
}

params <- list(distanceTolerated = 1000, minFragWidth = 200,
    distanceReading = 35, distanceNonreading = 50, tmRange = c(50, 55, 65),
    maxTmDifference = 5, readingPrimerAtRE1 = "prefer",
    checkSpecificity = TRUE, threePrimeLength = 18, uniqueOnly = FALSE,
    redesignNonUnique = TRUE, enzymePair = NULL, nBackup = 2,
    nEnzymePairs = 2)
out <- file.path(tempdir(), "smoke")

run <- function(id, rois, params, needUnique) {
    res <- runDesignJob(rois, genomeSpec(cfg, id),
        fourCprimeR::defaultEnzymePairs(), params, file.path(out, id),
        paste0("smoke_", id))
    sel <- res$selection
    cat(sprintf("  %s: chosen %s, covers %d of %d ROIs; second choice %s\n",
        id, sel$enzymePair, nrow(sel$selected), nrow(rois),
        paste(vapply(sel$additional, `[[`, "", "enzymePair"), collapse = ",")))
    all(file.exists(res$files)) && nrow(sel$selected) == nrow(rois) &&
        (!needUnique || all(sel$selected$primer_pair_unique))
}

installedId <- function(id)
    id %in% ids && isInstalled(genomeSpec(cfg, id)$package)
check("ce11 is installed (needed for the design test)", installedId("ce11"))
if (installedId("ce11"))
    check("design on ce11 examples with uniqueness check: every ROI gets a unique pair",
        run("ce11", exampleROIs(cfg, "ce11"), params, TRUE))
if (installedId("hg38")) {
    off <- params; off$checkSpecificity <- FALSE
    check("design on one hg38 example without uniqueness check",
        run("hg38", exampleROIs(cfg, "hg38")[1, ], off, FALSE))
}

if (length(failures)) {
    cat("\n", length(failures), " check(s) failed:\n  ",
        paste(failures, collapse = "\n  "), "\n", sep = "")
    quit(status = 1)
}
cat("\nAll checks passed.\n")
