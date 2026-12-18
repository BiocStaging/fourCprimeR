#' Design 4C-seq primers for several viewpoints
#'
#' Runs the complete workflow: prepares the regions of interest (ROIs),
#' finds non-blind fragment ends for every enzyme pair, designs reading and
#' non-reading primers with Primer3 and summarises which enzyme pairs work
#' for which ROIs.
#'
#' @inheritParams findFragmentEnds
#' @inheritParams designPrimers
#' @inheritParams checkPrimerSpecificity
#' @param checkSpecificity Logical; count genome-wide matches of every
#'     primer's 3' end with [checkPrimerSpecificity()] (default `FALSE`).
#'     When `TRUE`, primer pairs that are not unique are kept but ranked
#'     last, unless `uniqueOnly` is `TRUE`. The check scans the whole
#'     genome, which takes a minute or two for a mammalian genome.
#' @param uniqueOnly Logical; drop primer pairs whose primers are not unique
#'     in the genome (default `FALSE`). Needs `checkSpecificity = TRUE`.
#' @param redesignNonUnique Logical; for fragment ends where every primer
#'     pair includes a primer that is not unique, run Primer3 once more with
#'     every non-unique 3' end excluded (default `TRUE`). All 3'-terminal
#'     `threePrimeLength`-mers a primer could end with in the two windows are
#'     counted in the genome, and Primer3 may not end a primer on those that
#'     occur more than once. Unique pairs found this way are added after the
#'     fragment end's existing pairs, with `unique_retry_round` = 1. Used
#'     only with `checkSpecificity = TRUE`.
#'
#' @return A list with elements
#' \describe{
#'   \item{rois}{`GRanges` of the ROIs.}
#'   \item{fragmentEnds}{`GRanges` of fragment ends for which primers were
#'     found.}
#'   \item{primers}{`DataFrame` of primer pairs, see [designPrimers()] and
#'     [checkPrimerSpecificity()]; with `checkSpecificity = TRUE` also
#'     `unique_retry_round` (1 for pairs added by `redesignNonUnique`,
#'     else 0).}
#'   \item{primerRanges}{`GRanges` of primer locations.}
#'   \item{enzymePairs}{The enzyme pairs that were tested.}
#'   \item{enzymePairSummary}{`data.frame` of ROIs (rows) by enzyme pairs
#'     (columns); `TRUE` where primers were found.}
#'   \item{sharedEnzymePairs}{Enzyme pairs that work for all ROIs.}
#'   \item{parameters}{The parameters used.}
#' }
#'
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' if (nzchar(findPrimer3())) {
#'     res <- design4CPrimers(roiFile, fa)
#'     ## with the genome-wide uniqueness check of the primer 3' ends
#'     resU <- design4CPrimers(roiFile, fa, checkSpecificity = TRUE)
#'     table(resU$primers$primer_pair_unique)
#'     res$enzymePairSummary
#'     res$sharedEnzymePairs
#' }
#'
#' @export
design4CPrimers <- function(rois, genome, enzymePairs = defaultEnzymePairs(),
    distanceTolerated = 1000, minFragWidth = 200, distanceReading = 35,
    distanceNonreading = 50, tmRange = c(50, 55, 65), maxTmDifference = 5,
    primer3 = findPrimer3(), settingsFile = system.file("extdata",
        "primer3_settings.txt", package = "fourCprimeR"),
    tails = adapterTails(), readingPrimerAtRE1 = c("prefer", "force", "free"),
    checkSpecificity = FALSE, threePrimeLength = 18, uniqueOnly = FALSE,
    redesignNonUnique = TRUE, verbose = TRUE) {
    readingPrimerAtRE1 <- match.arg(readingPrimerAtRE1)
    if (uniqueOnly && !checkSpecificity)
        stop("uniqueOnly = TRUE needs checkSpecificity = TRUE")
    genome <- resolveGenome(genome)
    rois <- prepareROIs(rois, distanceTolerated)
    enzymePairs <- .checkEnzymePairs(enzymePairs)
    fe <- findFragmentEnds(rois, genome, enzymePairs, minFragWidth,
        verbose = verbose)
    primers <- .design(fe, distanceReading, distanceNonreading, tmRange,
        maxTmDifference, primer3, settingsFile, tails, readingPrimerAtRE1,
        verbose)
    if (checkSpecificity) {
        design <- function(f) .designPrimers(f, distanceReading,
            distanceNonreading, tmRange, maxTmDifference, primer3,
            settingsFile, tails, readingPrimerAtRE1, FALSE, mask = TRUE)
        primers <- .uniqueness(primers, fe, genome, threePrimeLength,
            redesignNonUnique, uniqueOnly, distanceReading,
            distanceNonreading, design, verbose)
    }
    if (verbose && nrow(primers) == 0)
        message("No primers were found for any ROI")
    summary <- summarizeEnzymePairs(primers, names(rois), enzymePairs$name)
    shared <- colnames(summary)[colSums(!summary) == 0]
    if (verbose && nrow(primers) > 0)
        message("Enzyme pairs that work for all ROIs: ",
            if (length(shared)) paste(shared, collapse = ", ") else "none")
    list(rois = rois,
        fragmentEnds = fe[fe$fe_name %in% primers$fe_name],
        primers = .toDataFrame(primers),
        primerRanges = primerRanges(primers),
        enzymePairs = enzymePairs,
        enzymePairSummary = summary,
        sharedEnzymePairs = shared,
        parameters = list(distanceTolerated = distanceTolerated,
            minFragWidth = minFragWidth, distanceReading = distanceReading,
            distanceNonreading = distanceNonreading, tmRange = tmRange,
            maxTmDifference = maxTmDifference, uniqueOnly = uniqueOnly,
            readingPrimerAtRE1 = readingPrimerAtRE1,
            checkSpecificity = checkSpecificity,
            threePrimeLength = if (checkSpecificity) threePrimeLength,
            redesignNonUnique = checkSpecificity && redesignNonUnique))
}

#' Which enzyme pairs work for which ROIs
#'
#' @param primers A primer table from [designPrimers()].
#' @param roiNames Names of all ROIs.
#' @param pairNames Names of all enzyme pairs tested.
#' @return A logical `data.frame` with ROIs as rows and enzyme pairs as
#'     columns; `TRUE` where at least one primer pair was found.
#' @examples
#' summarizeEnzymePairs(
#'     data.frame(ROI_name = c("a", "b"), RE_pair = c("X", "X")),
#'     c("a", "b"), c("X", "Y"))
#' @export
summarizeEnzymePairs <- function(primers, roiNames, pairNames) {
    m <- outer(roiNames, pairNames, Vectorize(function(r, p)
        any(primers$ROI_name == r & primers$RE_pair == p)))
    dimnames(m) <- list(roiNames, pairNames)
    as.data.frame(m)
}

#' Write fourCprimeR results to files
#'
#' Writes the full result as an RDS file, BED files of primer and
#' fragment-end locations, and (optionally) the primer ordering files
#' produced by [writeOrderingFiles()].
#'
#' @param result The output of [design4CPrimers()].
#' @param prefix Output path prefix.
#' @param ordering Logical; also write the ordering files.
#' @param enzymePair Passed to [selectPrimersToOrder()].
#' @param nBackup Passed to [selectPrimersToOrder()].
#' @param nEnzymePairs Passed to [selectPrimersToOrder()].
#' @return Invisibly, a named character vector of the files written.
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' if (nzchar(findPrimer3())) {
#'     res <- design4CPrimers(roiFile, fa, verbose = FALSE)
#'     files <- writeResults(res, file.path(tempdir(), "example"))
#'     files
#' }
#' @export
writeResults <- function(result, prefix, ordering = TRUE, enzymePair = NULL,
    nBackup = 2, nEnzymePairs = 2) {
    files <- c(rds = paste0(prefix, ".rds"),
        primerBed = paste0(prefix, "_primer_locations.bed"),
        fragmentBed = paste0(prefix, "_RE_fragments_with_primers_found.bed"))
    saveRDS(result, files[["rds"]])
    pr <- result$primerRanges
    .writeBed(pr, pr$primer_name, files[["primerBed"]])
    fe <- result$fragmentEnds
    .writeBed(fe, fe$fe_name, files[["fragmentBed"]],
        strands = ifelse(fe$RE1_side == "left", "+", "-"))
    if (ordering && nrow(result$primers) > 0) {
        sel <- selectPrimersToOrder(result, enzymePair, nBackup, nEnzymePairs)
        files <- c(files,
            orderingText = paste0(prefix, "_primers_to_order.txt"),
            orderingTable = paste0(prefix, "_primers_to_order.tsv"))
        writeOrderingFiles(sel, files[["orderingText"]],
            files[["orderingTable"]], result$parameters)
    }
    invisible(files)
}

#' Write a `GRanges` as a BED file
#' @param gr A `GRanges`.
#' @param name Names for the BED name column.
#' @param file Path of the file to write.
#' @param strands Strands for the BED strand column (`"*"` is written as
#'     `"."`).
#' @return `NULL`, invisibly; called for its side effect.
#' @noRd
.writeBed <- function(gr, name, file, strands = as.character(strand(gr))) {
    strands[strands == "*"] <- "."
    df <- data.frame(as.character(seqnames(gr)), start(gr) - 1, end(gr),
        name, 0, strands)
    write.table(df, file, sep = "\t", quote = FALSE, row.names = FALSE,
        col.names = FALSE)
}

#' Convert tables to S4Vectors DataFrames
#'
#' The exported functions return primer tables as `DataFrame`s; internally
#' the package works on `data.frame`s. `.toDataFrame()` converts every
#' `data.frame` in `x` (a table, or a list of tables and other elements,
#' recursively); `.toPlain()` does the reverse, so that functions accept
#' either kind of table.
#' @param x A table or a list.
#' @return `x` with its tables converted.
#' @noRd
.toDataFrame <- function(x) {
    if (is.data.frame(x))
        return(S4Vectors::DataFrame(x, check.names = FALSE))
    if (is.list(x)) x[] <- lapply(x, .toDataFrame)
    x
}

#' @rdname dot-toDataFrame
#' @noRd
.toPlain <- function(x) {
    if (is(x, "DataFrame")) return(as.data.frame(x, optional = TRUE))
    if (is.list(x) && !is.data.frame(x)) x[] <- lapply(x, .toPlain)
    x
}
