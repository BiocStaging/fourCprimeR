## Background design job --------------------------------------------------
##
## runDesignJob() runs in a separate R process (callr::r_bg), so it must be
## self-contained: it only uses its arguments and namespaced calls. Its
## messages go to a log file that the app shows as progress.

runDesignJob <- function(rois, genome, enzymePairs, params, outDir, prefix) {
    suppressPackageStartupMessages(library(fourCprimeR))
    step <- function(...) message("[step] ", ...)
    if (!nzchar(fourCprimeR::findPrimer3()))
        stop("Primer3 (primer3_core) was not found on this server. ",
            "Install it (e.g. 'apt-get install primer3' or ",
            "'brew install primer3') or set PRIMER3_CORE to its path.")

    step("Loading genome ", genome$id)
    g <- fourCprimeR::resolveGenome(genome$package)
    seqlens <- Seqinfo::seqlengths(g)

    gr <- fourCprimeR::prepareROIs(rois, params$distanceTolerated)
    chr <- as.character(Seqinfo::seqnames(gr))
    missing <- unique(chr[!chr %in% names(seqlens)])
    if (length(missing)) {
        hint <- ""
        alt <- ifelse(startsWith(missing, "chr"), sub("^chr", "", missing),
            paste0("chr", missing))
        if (any(alt %in% names(seqlens)))
            hint <- paste0(" This build names its sequences '",
                alt[alt %in% names(seqlens)][1], "', not '",
                missing[alt %in% names(seqlens)][1], "'.")
        main <- names(seqlens)[!grepl("_", names(seqlens))]
        stop("ROI chromosome name(s) not found in ", genome$id, ": ",
            paste(missing, collapse = ", "), ".", hint,
            " Sequence names in this build: ",
            paste(head(main, 12), collapse = ", "),
            if (length(main) > 12) ", ..." else "",
            ". Did you choose the right genome build?", call. = FALSE)
    }
    tooFar <- BiocGenerics::end(gr) > seqlens[chr]
    if (any(tooFar))
        stop("ROI(s) beyond the end of the chromosome in ", genome$id, ": ",
            paste(names(gr)[tooFar], collapse = ", "), call. = FALSE)

    step("Designing primers for ", length(gr), " ROI(s) and ",
        nrow(enzymePairs), " enzyme pair(s)")
    res <- fourCprimeR::design4CPrimers(gr, g, enzymePairs = enzymePairs,
        distanceTolerated = params$distanceTolerated,
        minFragWidth = params$minFragWidth,
        distanceReading = params$distanceReading,
        distanceNonreading = params$distanceNonreading,
        tmRange = params$tmRange, maxTmDifference = params$maxTmDifference,
        readingPrimerAtRE1 = params$readingPrimerAtRE1,
        checkSpecificity = params$checkSpecificity,
        threePrimeLength = params$threePrimeLength,
        uniqueOnly = params$uniqueOnly,
        redesignNonUnique = params$redesignNonUnique, verbose = TRUE)
    res$parameters$genome <- genome$id

    step("Writing result files")
    dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
    files <- fourCprimeR::writeResults(res, file.path(outDir, prefix),
        enzymePair = params$enzymePair, nBackup = params$nBackup,
        nEnzymePairs = params$nEnzymePairs)
    sel <- if (nrow(res$primers) > 0)
        fourCprimeR::selectPrimersToOrder(res, params$enzymePair,
            params$nBackup, params$nEnzymePairs)
    zipFile <- file.path(outDir, paste0(prefix, ".zip"))
    old <- setwd(outDir)
    on.exit(setwd(old), add = TRUE)
    utils::zip(basename(zipFile), basename(files), flags = "-q")
    step("Done")
    list(result = res, selection = sel, files = c(files, zip = zipFile))
}
