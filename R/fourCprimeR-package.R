#' fourCprimeR: primer and restriction-enzyme design for 4C-seq
#'
#' fourCprimeR designs reading and non-reading inverse-PCR primers for 4C-seq
#' viewpoints and chooses a pair of restriction enzymes that works for as many
#' viewpoints as possible, so that several viewpoints can be profiled from a
#' single 4C template.
#'
#' The main entry point is [design4CPrimers()], followed by
#' [selectPrimersToOrder()] and [writeOrderingFiles()]. See the package
#' vignette (`vignette("fourCprimeR")`) for a complete walk-through.
#'
#' @importFrom BiocGenerics start end width strand
#' @importFrom Biostrings DNAStringSet DNAString matchPattern
#'     reverseComplement readDNAStringSet subseq
#' @importFrom GenomicRanges GRanges distance
#' @importFrom IRanges IRanges findOverlaps
#' @importFrom S4Vectors mcols mcols<- queryHits subjectHits
#' @importFrom Seqinfo seqnames seqlengths
#' @importFrom methods is
#' @importFrom stats setNames
#' @importFrom utils read.table write.table head
#' @keywords internal
"_PACKAGE"
