#' Read and prepare regions of interest (viewpoints)
#'
#' `readROIs()` reads a tab-separated file of regions of interest (ROIs).
#' `prepareROIs()` turns a file, `data.frame` or `GRanges` of ROIs into a
#' `GRanges` object used by the rest of the package.
#'
#' The ROI file is tab-separated and in one of two formats, detected from
#' its columns:
#' \itemize{
#'   \item fourCprimeR format: two or three columns and no header: the ROI
#'     name, its coordinates (`chr:start-end` or `chr:position`; commas are
#'     allowed) and, optionally, the distance (bp) around the ROI in which a
#'     viewpoint fragment may be placed.
#'   \item BED: `chr`, `start`, `end` and optionally `name`, with a 0-based
#'     start as in every BED file (converted to 1-based coordinates). Further
#'     BED columns (score, strand, ...) are ignored, as are `track` and
#'     `browser` lines. ROIs without a name are named `chr:start-end`
#'     (1-based). Every ROI then uses `distanceTolerated`.
#' }
#' Empty lines and lines starting with `#` are skipped in both formats.
#'
#' @param file Path to the ROI file.
#' @param header Logical; whether a fourCprimeR-format file has a header
#'     line with the column names `ROI_name`, `coordinates` and optionally
#'     `distance_tolerated`. Not used for BED files.
#' @param rois A path to an ROI file, a `data.frame` with columns
#'     `ROI_name`, `coordinates` and optionally `distance_tolerated`, or a
#'     named `GRanges` (optionally with a `distance_tolerated` metadata
#'     column).
#' @param distanceTolerated Default distance (bp) around each ROI in which
#'     viewpoint fragments are searched, used for ROIs that do not specify
#'     their own.
#'
#' @return `readROIs()` returns a `data.frame`. `prepareROIs()` returns a
#'     `GRanges` named by ROI with a `distance_tolerated` metadata column.
#'
#' @examples
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' readROIs(roiFile)
#' prepareROIs(roiFile, distanceTolerated = 1000)
#'
#' ## the same ROIs as a BED file
#' bed <- tempfile(fileext = ".bed")
#' writeLines(c("chr19\t11379999\t11380000\tEPOR_promoter",
#'     "chr19\t11384599\t11384600"), bed)
#' readROIs(bed)
#'
#' @export
readROIs <- function(file, header = FALSE) {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[nzchar(trimws(lines)) &
        !grepl("^\\s*(#|track\\b|browser\\b)", lines)]
    if (length(lines) == 0)
        stop("ROI file has no ROIs")
    if (!header && .isBed(lines))
        return(.readBedROIs(lines))
    tab <- read.table(text = lines, header = header, sep = "\t",
        stringsAsFactors = FALSE, quote = "\"'")
    valid <- c("ROI_name", "coordinates", "distance_tolerated")
    if (header) {
        if (!all(colnames(tab) %in% valid))
            stop("ROI file has invalid column names; allowed: ",
                paste(valid, collapse = ", "))
    } else if (ncol(tab) %in% c(2, 3)) {
        colnames(tab) <- valid[seq_len(ncol(tab))]
    } else {
        stop("ROI file must have 2 or 3 tab-separated columns")
    }
    tab$ROI_name <- gsub("\\s+", "_", trimws(tab$ROI_name))
    tab
}

#' Whether ROI file lines are in BED format
#'
#' BED lines have whole numbers in columns 2 and 3. In the fourCprimeR format
#' column 2 holds chr:start-end, so the two cannot be confused.
#' @param lines Non-empty, non-comment lines of the ROI file.
#' @return `TRUE` or `FALSE`.
#' @noRd
.isBed <- function(lines) {
    f <- strsplit(lines, "\t", fixed = TRUE)
    if (any(lengths(f) < 3)) return(FALSE)
    num <- function(i) all(grepl("^[0-9]+$",
        trimws(vapply(f, `[`, "", i))))
    num(2) && num(3)
}

#' Read ROIs from BED lines
#'
#' Converts 0-based starts to 1-based coordinates and names unnamed ROIs
#' `chr:start-end`.
#' @param lines BED lines.
#' @return A `data.frame` with columns `ROI_name` and `coordinates`.
#' @noRd
.readBedROIs <- function(lines) {
    f <- strsplit(lines, "\t", fixed = TRUE)
    col <- function(i) trimws(vapply(f, function(x)
        if (length(x) >= i) x[i] else "", ""))
    chrom <- col(1)
    start <- as.numeric(col(2)) + 1
    end <- as.numeric(col(3))
    bad <- end < start
    if (any(bad))
        stop("BED end must be larger than start: ",
            paste(lines[bad], collapse = "; "))
    coords <- paste0(chrom, ":", format(start, scientific = FALSE,
        trim = TRUE), "-", format(end, scientific = FALSE, trim = TRUE))
    name <- col(4)
    name[name == "" | name == "."] <- coords[name == "" | name == "."]
    data.frame(ROI_name = gsub("\\s+", "_", name), coordinates = coords,
        stringsAsFactors = FALSE)
}

#' @rdname readROIs
#' @export
prepareROIs <- function(rois, distanceTolerated = 1000) {
    if (is.character(rois) && length(rois) == 1)
        rois <- readROIs(rois)
    if (is(rois, "GRanges")) {
        if (is.null(names(rois)))
            stop("a GRanges of ROIs must be named")
        gr <- rois
        mcols(gr) <- NULL
        dist <- mcols(rois)$distance_tolerated
    } else if (is.data.frame(rois)) {
        missingCols <- setdiff(c("ROI_name", "coordinates"), names(rois))
        if (length(missingCols))
            stop("a data.frame of ROIs needs columns 'ROI_name' and ",
                "'coordinates' (e.g. \"chr1:1000-2000\"); missing: ",
                paste(missingCols, collapse = ", "),
                ". Read BED files with readROIs().")
        gr <- .parseCoordinates(rois$coordinates)
        names(gr) <- gsub("\\s+", "_", trimws(rois$ROI_name))
        dist <- rois$distance_tolerated
    } else {
        stop("'rois' must be a file path, a data.frame or a GRanges")
    }
    if (length(gr) == 0)
        stop("no ROIs given")
    if (anyDuplicated(names(gr)))
        stop("ROI names must be unique")
    if (is.null(dist))
        dist <- distanceTolerated
    dist[is.na(dist)] <- distanceTolerated
    if (any(dist < 0))
        stop("'distance_tolerated' must be non-negative")
    mcols(gr)$distance_tolerated <- rep_len(as.numeric(dist), length(gr))
    gr
}

#' Parse ROI coordinates
#'
#' Accepts `chr:start-end` or `chr:position`, with commas and spaces ignored.
#' @param coordinates Character vector of coordinates.
#' @return A `GRanges`.
#' @noRd
.parseCoordinates <- function(coordinates) {
    coords <- gsub("[,[:space:]]", "", coordinates)
    pattern <- "^(.+):([0-9]+)(-([0-9]+))?$"
    bad <- !grepl(pattern, coords)
    if (any(bad))
        stop("cannot parse coordinates: ",
            paste(coordinates[bad], collapse = ", "))
    chrom <- sub(pattern, "\\1", coords)
    start <- as.numeric(sub(pattern, "\\2", coords))
    end <- sub(pattern, "\\4", coords)
    end[end == ""] <- sub(pattern, "\\2", coords)[end == ""]
    end <- as.numeric(end)
    if (any(end < start))
        stop("ROI end coordinates must not be smaller than start coordinates")
    GRanges(chrom, IRanges(start, end))
}

## Genome handling --------------------------------------------------------

.knownGenomes <- c(
    hg38 = "BSgenome.Hsapiens.UCSC.hg38",
    hg19 = "BSgenome.Hsapiens.UCSC.hg19",
    mm10 = "BSgenome.Mmusculus.UCSC.mm10",
    mm39 = "BSgenome.Mmusculus.UCSC.mm39",
    mm9 = "BSgenome.Mmusculus.UCSC.mm9")

#' Resolve a genome argument
#'
#' Accepts a `BSgenome` object, a `DNAStringSet` with named sequences, a path
#' to a FASTA file, a BSgenome package name or a short genome name
#' (`"hg38"`, `"hg19"`, `"mm39"`, `"mm10"`, `"mm9"`).
#'
#' @param genome See description.
#' @return A `BSgenome` or a named `DNAStringSet`.
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' resolveGenome(fa)
#' @export
resolveGenome <- function(genome) {
    if (is(genome, "BSgenome") || is(genome, "DNAStringSet")) {
        g <- genome
    } else if (is.character(genome) && length(genome) == 1) {
        if (file.exists(genome)) {
            g <- readDNAStringSet(genome)
            names(g) <- sub("\\s.*$", "", names(g))
        } else {
            pkg <- if (genome %in% names(.knownGenomes))
                .knownGenomes[[genome]] else genome
            if (!requireNamespace(pkg, quietly = TRUE))
                stop("genome package '", pkg, "' is not installed; ",
                    "install it with BiocManager::install(\"", pkg, "\")")
            g <- getExportedValue(pkg, pkg)
        }
    } else {
        stop("'genome' must be a BSgenome, a DNAStringSet, a FASTA path or ",
            "a genome/BSgenome package name")
    }
    if (is(g, "DNAStringSet") && is.null(names(g)))
        stop("DNAStringSet genome sequences must be named")
    g
}

#' Sequence lengths of a genome
#' @param genome A `BSgenome` or a named `DNAStringSet`.
#' @return A named vector of sequence lengths.
#' @noRd
.genomeSeqlengths <- function(genome) {
    if (is(genome, "BSgenome")) seqlengths(genome)
    else setNames(width(genome), names(genome))
}

#' Extract a genome region as a string
#' @param genome A `BSgenome` or a named `DNAStringSet`.
#' @param chrom Sequence name.
#' @param start,end 1-based start and end of the region.
#' @return A character string of the plus-strand sequence.
#' @noRd
.getSequence <- function(genome, chrom, start, end) {
    if (is(genome, "BSgenome")) {
        gr <- GRanges(chrom, IRanges(start, end))
        return(as.character(BSgenome::getSeq(genome, gr)))
    }
    as.character(subseq(genome[chrom], start = start, end = end))
}
