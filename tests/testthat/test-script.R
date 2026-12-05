## The command-line script with enzyme names and manual sites in its
## --enzyme_pairs file. Needs Primer3 and optparse; runs the installed
## package in a separate R process.

test_that("the command-line script accepts enzyme names and manual sites", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    skip_if_not_installed("optparse")
    script <- system.file("scripts", "run_fourCprimeR.R",
        package = "fourCprimeR")
    expect_true(nzchar(script))
    dir <- tempfile("script_test")
    dir.create(dir)
    known <- knownEnzymes()
    ## each of the 14 enzymes once as RE1, by name, without a name column,
    ## and two manual pairs given as sites
    first <- c(names(known), "GATC", "GANTC")
    second <- c(vapply(known, partnerOf, ""), "CTAG", "TTAA")
    pairsFile <- file.path(dir, "pairs.tsv")
    write.table(data.frame(firstCutter = first, secondCutter = second),
        pairsFile, sep = "\t", quote = FALSE, row.names = FALSE)
    roiFile <- file.path(dir, "rois.txt")
    writeLines("centre\tEPOR_locus:60000-60000", roiFile)
    prefix <- file.path(dir, "out")
    log <- system2(file.path(R.home("bin"), "Rscript"),
        c(shQuote(script), "-f", shQuote(roiFile), "-g", shQuote(locus()),
            "--enzyme_pairs", shQuote(pairsFile), "-d", "15000",
            "--output_prefix", shQuote(prefix)),
        stdout = TRUE, stderr = TRUE)
    status <- attr(log, "status")
    expect_true(is.null(status) || status == 0,
        info = paste(log, collapse = "\n"))
    res <- readRDS(paste0(prefix, ".rds"))
    expect_identical(res$enzymePairs$name, paste(first, second, sep = "_"))
    expect_identical(res$enzymePairs$firstCutter,
        c(unname(known), "GATC", "GANTC"))
    expect_setequal(names(which(unlist(res$enzymePairSummary[1, ]))),
        res$enzymePairs$name)
    expect_true(length(list.files(dir, pattern = "^out")) > 1)
})
