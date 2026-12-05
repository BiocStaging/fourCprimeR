## Shared by test-all-enzymes.R and test-script.R.

## A partner whose site differs from, and does not contain or lie within,
## the enzyme's site, so the pair digests sensibly.
partnerOf <- function(site) {
    known <- knownEnzymes()
    for (p in c("DpnII", "NlaIII", "Csp6I")) {
        s <- known[[p]]
        if (!grepl(s, site, fixed = TRUE) && !grepl(site, s, fixed = TRUE))
            return(p)
    }
    stop("no partner for ", site)
}

allEnzymePairs <- function() {
    known <- knownEnzymes()
    first <- second <- character(0)
    for (e in names(known)) {
        p <- partnerOf(known[[e]])
        first <- c(first, e, p)
        second <- c(second, p, e)
    }
    keep <- !duplicated(paste(first, second))
    named <- makeEnzymePairs(firstCutter = first[keep],
        secondCutter = second[keep])
    manual <- makeEnzymePairs(c("manual_GATC_CTAG", "manual_GANTC_TTAA"),
        c("gatc", "GANTC"), c("CTAG", "TTAA"))
    rbind(named, manual)
}

locus <- function()
    system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
