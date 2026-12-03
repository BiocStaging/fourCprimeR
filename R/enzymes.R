#' Restriction enzyme pairs for 4C-seq
#'
#' `defaultEnzymePairs()` returns the restriction enzyme pairs that
#' fourCprimeR tests by default. `makeEnzymePairs()` builds a table of
#' custom pairs in the same format.
#'
#' In 4C-seq the chromatin is first digested with the first cutter (RE1),
#' ligated, then digested with the second cutter (RE2) and ligated again.
#' The reading primer is placed next to the RE1 site and the non-reading
#' primer next to the RE2 site of the viewpoint fragment.
#'
#' @param name Character vector of pair names (for example `"DpnII_BfaI"`).
#' @param firstCutter Character vector of first-cutter (RE1) recognition
#'     sequences.
#' @param secondCutter Character vector of second-cutter (RE2) recognition
#'     sequences.
#'
#' @return A `data.frame` with columns `name`, `firstCutter` and
#'     `secondCutter`, one row per enzyme pair.
#'
#' @examples
#' defaultEnzymePairs()
#' makeEnzymePairs("DpnII_BfaI", "GATC", "CTAG")
#'
#' @export
defaultEnzymePairs <- function() {
    makeEnzymePairs(
        name = c("DpnII_BfaI", "Csp6I_BfaI", "DpnII_Csp6I", "NlaIII_BfaI",
            "NlaIII_Csp6I", "NlaIII_DpnII"),
        firstCutter = c("GATC", "GTAC", "GATC", "CATG", "CATG", "CATG"),
        secondCutter = c("CTAG", "CTAG", "GTAC", "CTAG", "GTAC", "GATC"))
}

#' @rdname defaultEnzymePairs
#' @export
makeEnzymePairs <- function(name, firstCutter, secondCutter) {
    firstCutter <- toupper(firstCutter)
    secondCutter <- toupper(secondCutter)
    if (length(unique(lengths(list(name, firstCutter, secondCutter)))) != 1)
        stop("'name', 'firstCutter' and 'secondCutter' must have equal length")
    motifs <- c(firstCutter, secondCutter)
    if (!all(grepl("^[ACGTRYSWKMBDHVN]+$", motifs)))
        stop("enzyme recognition sequences must be DNA (IUPAC codes allowed)")
    if (anyDuplicated(name))
        stop("enzyme pair names must be unique")
    data.frame(name = name, firstCutter = firstCutter,
        secondCutter = secondCutter, stringsAsFactors = FALSE)
}

.checkEnzymePairs <- function(enzymePairs) {
    needed <- c("name", "firstCutter", "secondCutter")
    if (!is.data.frame(enzymePairs) || !all(needed %in% names(enzymePairs)))
        stop("'enzymePairs' must be a data.frame as returned by ",
            "defaultEnzymePairs() or makeEnzymePairs()")
    makeEnzymePairs(enzymePairs$name, enzymePairs$firstCutter,
        enzymePairs$secondCutter)
}
