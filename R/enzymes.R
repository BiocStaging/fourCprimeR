#' Restriction enzyme pairs for 4C-seq
#'
#' `defaultEnzymePairs()` returns the restriction enzyme pairs that
#' fourCprimeR tests by default. `makeEnzymePairs()` builds a table of
#' custom pairs in the same format. `knownEnzymes()` lists the enzymes that
#' `makeEnzymePairs()` accepts by name.
#'
#' In 4C-seq the chromatin is first digested with the first cutter (RE1),
#' ligated, then digested with the second cutter (RE2) and ligated again.
#' The reading primer is placed next to the RE1 site and the non-reading
#' primer next to the RE2 site of the viewpoint fragment.
#'
#' Each cutter can be given as a recognition sequence (IUPAC codes allowed)
#' or as an enzyme name from `knownEnzymes()` (case is ignored), so
#' `makeEnzymePairs(firstCutter = "HindIII", secondCutter = "DpnII")` and
#' `makeEnzymePairs(firstCutter = "AAGCTT", secondCutter = "GATC")` give the
#' same pair. Recognition sites must be palindromic (read the same on both
#' strands, as for the enzymes used in 4C-seq): fragment ends are found on
#' the plus strand only, so other sites are rejected. Enzymes with a 6 bp
#' site, such as HindIII or EcoRI, cut on average every 4 kb, so as a first
#' cutter they usually need a larger `distanceTolerated` than the default
#' 1 kb.
#'
#' @param name Character vector of pair names (for example `"DpnII_BfaI"`).
#'     By default, the two cutters as given, joined by `"_"`.
#' @param firstCutter Character vector of first cutters (RE1): recognition
#'     sequences or enzyme names from `knownEnzymes()`.
#' @param secondCutter Character vector of second cutters (RE2), as
#'     `firstCutter`.
#'
#' @return `defaultEnzymePairs()` and `makeEnzymePairs()`: a `data.frame`
#'     with columns `name`, `firstCutter` and `secondCutter` (recognition
#'     sequences), one row per enzyme pair. `knownEnzymes()`: a named
#'     character vector of recognition sequences.
#'
#' @examples
#' defaultEnzymePairs()
#' makeEnzymePairs("DpnII_BfaI", "GATC", "CTAG")
#' makeEnzymePairs(firstCutter = "HindIII", secondCutter = "DpnII")
#' knownEnzymes()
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
makeEnzymePairs <- function(name = paste(firstCutter, secondCutter, sep = "_"),
    firstCutter, secondCutter) {
    force(name)
    firstCutter <- .enzymeSite(firstCutter)
    secondCutter <- .enzymeSite(secondCutter)
    if (length(unique(lengths(list(name, firstCutter, secondCutter)))) != 1)
        stop("'name', 'firstCutter' and 'secondCutter' must have equal length")
    motifs <- c(firstCutter, secondCutter)
    if (!all(grepl("^[ACGTRYSWKMBDHVN]+$", motifs)))
        stop("enzymes must be DNA recognition sequences (IUPAC codes ",
            "allowed) or names from knownEnzymes()")
    notPalindromic <- unique(motifs[!.isPalindromicSite(motifs)])
    if (length(notPalindromic))
        stop("recognition site(s) not palindromic: ",
            paste(notPalindromic, collapse = ", "), ". fourCprimeR supports ",
            "enzymes whose site reads the same on both strands (such as ",
            "GATC or GANTC), as used for 4C-seq; it does not search the ",
            "minus strand for other sites")
    if (anyDuplicated(name))
        stop("enzyme pair names must be unique")
    data.frame(name = name, firstCutter = firstCutter,
        secondCutter = secondCutter, stringsAsFactors = FALSE)
}

#' @rdname defaultEnzymePairs
#' @export
knownEnzymes <- function() {
    c(DpnII = "GATC", MboI = "GATC", Sau3AI = "GATC", Csp6I = "GTAC",
        CviQI = "GTAC", NlaIII = "CATG", BfaI = "CTAG", MseI = "TTAA",
        MluCI = "AATT", HindIII = "AAGCTT", EcoRI = "GAATTC",
        BglII = "AGATCT", BamHI = "GGATCC", XbaI = "TCTAGA")
}

#' Whether recognition sites read the same on both strands
#'
#' A site is palindromic if it equals its reverse complement, IUPAC codes
#' included (GANTC is, GAGTC is not). Fragment ends are found by searching
#' the plus strand only, which finds every site of a palindromic enzyme.
#' @param sites Character vector of upper-case IUPAC sequences.
#' @return A logical vector.
#' @noRd
.isPalindromicSite <- function(sites) {
    as.character(reverseComplement(DNAStringSet(sites))) == sites
}

#' Turn enzyme names into recognition sites
#'
#' Names from [knownEnzymes()] (any case) become their sites; sequences are
#' upper-cased.
#' @param x Character vector of enzyme names or sequences.
#' @return A character vector of recognition sites.
#' @noRd
.enzymeSite <- function(x) {
    known <- knownEnzymes()
    i <- match(tolower(x), tolower(names(known)))
    ifelse(is.na(i), toupper(x), unname(known[i]))
}

#' Validate an enzyme pair table
#'
#' Rebuilds the table with [makeEnzymePairs()], so enzyme names become
#' recognition sites and invalid or non-palindromic sites are rejected. Pairs
#' without a `name` column are named after their cutters.
#' @param enzymePairs A `data.frame` with columns `firstCutter`,
#'     `secondCutter` and optionally `name`.
#' @return A `data.frame` as returned by [makeEnzymePairs()].
#' @noRd
.checkEnzymePairs <- function(enzymePairs) {
    needed <- c("firstCutter", "secondCutter")
    if (!is.data.frame(enzymePairs) || !all(needed %in% names(enzymePairs)))
        stop("'enzymePairs' must be a data.frame as returned by ",
            "defaultEnzymePairs() or makeEnzymePairs()")
    first <- as.character(enzymePairs$firstCutter)
    second <- as.character(enzymePairs$secondCutter)
    name <- if ("name" %in% names(enzymePairs))
        as.character(enzymePairs$name) else paste(first, second, sep = "_")
    makeEnzymePairs(name, first, second)
}
