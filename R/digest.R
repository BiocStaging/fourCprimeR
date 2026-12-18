#' Find non-blind 4C fragment ends around regions of interest
#'
#' Digests the genome around each region of interest (ROI) in silico with
#' every enzyme pair and returns the non-blind fragment ends that can serve
#' as 4C viewpoints.
#'
#' A fragment end runs from a first-cutter (RE1) site to the nearest
#' second-cutter (RE2) site on one side, with no other RE1 site in between.
#' The reading primer is later placed next to the RE1 site and the
#' non-reading primer next to the RE2 site.
#'
#' @param rois ROIs as accepted by [prepareROIs()].
#' @param genome A genome as accepted by [resolveGenome()].
#' @param enzymePairs A `data.frame` of enzyme pairs, see
#'     [defaultEnzymePairs()].
#' @param minFragWidth Minimum fragment-end width (bp); shorter fragment
#'     ends are discarded.
#' @param distanceTolerated Default search distance around each ROI, used
#'     when `rois` does not specify one (see [prepareROIs()]).
#' @param verbose Logical; print progress messages.
#'
#' @return A `GRanges` of fragment ends, named
#'     `<ROI>_<enzyme pair>_fe_<rank>`, ordered within each ROI and enzyme
#'     pair by distance to the ROI. Metadata columns: `ROI`, `RE_pair`,
#'     `fe_id`, `fe_name`, `RE1_side` (`"left"` or `"right"`), `frag_width`,
#'     `distance_to_ROI`, `viewpoint_pos`, `first_cutter`, `second_cutter`
#'     and `fe_sequence` (plus-strand sequence).
#'
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' fe <- findFragmentEnds(roiFile, fa, defaultEnzymePairs())
#' fe
#'
#' @export
findFragmentEnds <- function(rois, genome, enzymePairs = defaultEnzymePairs(),
    minFragWidth = 200, distanceTolerated = 1000, verbose = TRUE) {
    rois <- prepareROIs(rois, distanceTolerated)
    genome <- resolveGenome(genome)
    enzymePairs <- .checkEnzymePairs(enzymePairs)
    chromLengths <- .genomeSeqlengths(genome)
    missingChrom <- setdiff(as.character(seqnames(rois)), names(chromLengths))
    if (length(missingChrom))
        stop("ROI chromosome(s) not in genome: ",
            paste(missingChrom, collapse = ", "))
    res <- lapply(seq_along(rois), function(i) {
        if (verbose) message("Digesting region around ROI ", names(rois)[i])
        .digestOneROI(rois[i], genome, chromLengths, enzymePairs,
            minFragWidth)
    })
    res <- unlist(GenomicRanges::GRangesList(res), use.names = FALSE)
    names(res) <- res$fe_name
    res
}

#' Find fragment ends around one ROI for every enzyme pair
#'
#' Digests the region within `distance_tolerated` of the ROI (clipped to the
#' chromosome) with each enzyme pair and keeps fragment ends wider than
#' `minFragWidth`.
#' @param roi A length-1 `GRanges` from [prepareROIs()].
#' @param genome A resolved genome, see [resolveGenome()].
#' @param chromLengths Named chromosome lengths from `.genomeSeqlengths()`.
#' @param enzymePairs A checked enzyme pair table.
#' @param minFragWidth Minimum fragment-end width (bp).
#' @return A `GRanges` of fragment ends as described in [findFragmentEnds()],
#'     empty if none were found.
#' @noRd
.digestOneROI <- function(roi, genome, chromLengths, enzymePairs,
    minFragWidth) {
    chrom <- as.character(seqnames(roi))
    d <- roi$distance_tolerated
    regStart <- max(1, start(roi) - d)
    regEnd <- min(end(roi) + d, chromLengths[[chrom]])
    regSeq <- .getSequence(genome, chrom, regStart, regEnd)
    out <- lapply(seq_len(nrow(enzymePairs)), function(j) {
        fe <- .fragmentEndsInSequence(regSeq, enzymePairs$firstCutter[j],
            enzymePairs$secondCutter[j])
        fe <- fe[fe$end - fe$start + 1 > minFragWidth, , drop = FALSE]
        if (nrow(fe) == 0) return(NULL)
        .fragmentEndsToGRanges(fe, roi, chrom, regStart, regSeq,
            enzymePairs[j, ])
    })
    out <- out[!vapply(out, is.null, logical(1))]
    if (length(out) == 0) return(GRanges())
    unlist(GenomicRanges::GRangesList(out), use.names = FALSE)
}

#' Locate fragment ends in a DNA sequence
#'
#' Searches the plus strand only, which finds every site of the palindromic
#' enzymes that [makeEnzymePairs()] accepts. A fragment end with RE1 on the
#' left runs from an RE1 site to the first RE2 site after it, provided no
#' other RE1 site comes first; one with RE1 on the right runs from the last
#' RE2 site before an RE1 site to that RE1 site.
#' @param regSeq The sequence (a character string).
#' @param firstCutter,secondCutter Recognition sites of RE1 and RE2.
#' @return A `data.frame` of fragment ends in sequence coordinates, with
#'     columns `start`, `end` and `side` (the side RE1 is on, `"left"` or
#'     `"right"`).
#' @noRd
.fragmentEndsInSequence <- function(regSeq, firstCutter, secondCutter) {
    empty <- data.frame(start = integer(0), end = integer(0),
        side = character(0))
    dna <- DNAString(regSeq)
    re1 <- IRanges::ranges(matchPattern(firstCutter, dna, fixed = "subject"))
    re2 <- IRanges::ranges(matchPattern(secondCutter, dna, fixed = "subject"))
    if (length(re1) == 0 || length(re2) == 0) return(empty)
    s1 <- start(re1); e1 <- end(re1); s2 <- start(re2); e2 <- end(re2)
    n1 <- length(re1); n2 <- length(re2)
    nextRE1 <- c(s1[-1], nchar(regSeq) + 1)
    prevRE1 <- c(0, e1[-n1])
    ## RE1 on the left: first RE2 after this RE1 and before the next RE1
    r <- findInterval(e1, s2) + 1
    okR <- r <= n2
    okR[okR] <- e2[r[okR]] < nextRE1[okR]
    right <- data.frame(start = s1[okR], end = e2[r[okR]],
        side = rep("left", sum(okR)))
    ## RE1 on the right: last RE2 before this RE1 and after the previous RE1
    l <- findInterval(s1 - 1, e2)
    okL <- l >= 1
    okL[okL] <- s2[l[okL]] > prevRE1[okL]
    left <- data.frame(start = s2[l[okL]], end = e1[okL],
        side = rep("right", sum(okL)))
    rbind(right, left, empty)
}

#' Turn fragment ends of one ROI and enzyme pair into a `GRanges`
#'
#' Converts sequence coordinates to genome coordinates, orders the fragment
#' ends by distance to the ROI and adds the metadata columns described in
#' [findFragmentEnds()].
#' @param fe A `data.frame` from `.fragmentEndsInSequence()`.
#' @param roi A length-1 `GRanges` of the ROI.
#' @param chrom Chromosome name.
#' @param regStart Genome position of the first base of `regSeq`.
#' @param regSeq The digested sequence.
#' @param pair One row of the enzyme pair table.
#' @return A `GRanges` of fragment ends.
#' @noRd
.fragmentEndsToGRanges <- function(fe, roi, chrom, regStart, regSeq, pair) {
    gr <- GRanges(chrom, IRanges(fe$start + regStart - 1,
        fe$end + regStart - 1))
    dist <- distance(.stripGRanges(roi), gr)
    o <- order(dist, start(gr), end(gr))
    gr <- gr[o]
    fe <- fe[o, , drop = FALSE]
    nRE1 <- nchar(pair$firstCutter)
    roiName <- names(roi)
    mcols(gr) <- S4Vectors::DataFrame(
        ROI = roiName,
        RE_pair = pair$name,
        fe_id = seq_along(gr),
        fe_name = paste(roiName, pair$name, "fe", seq_along(gr), sep = "_"),
        RE1_side = fe$side,
        frag_width = width(gr),
        distance_to_ROI = dist[o],
        viewpoint_pos = ifelse(fe$side == "left", start(gr) + nRE1,
            end(gr) - nRE1),
        first_cutter = pair$firstCutter,
        second_cutter = pair$secondCutter,
        fe_sequence = substring(regSeq, fe$start, fe$end))
    gr
}

#' Remove names and metadata columns from a `GRanges`
#' @param gr A `GRanges`.
#' @return `gr` without names and metadata columns.
#' @noRd
.stripGRanges <- function(gr) {
    names(gr) <- NULL
    mcols(gr) <- NULL
    gr
}
