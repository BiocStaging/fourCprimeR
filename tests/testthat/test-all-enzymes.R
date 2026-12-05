## Every enzyme in knownEnzymes() as RE1 and as RE2, plus manually entered
## sites (one with an IUPAC code), on the bundled 120 kb EPOR locus.

## partnerOf(), allEnzymePairs() and locus() are in helper-enzymes.R.

test_that("all known enzymes and manual sites give valid enzyme pairs", {
    ep <- allEnzymePairs()
    known <- knownEnzymes()
    expect_false(anyDuplicated(ep$name) > 0)
    for (e in names(known)) {
        expect_true(any(ep$firstCutter == known[[e]] &
            startsWith(ep$name, paste0(e, "_"))), info = e)
        expect_true(any(ep$secondCutter == known[[e]] &
            endsWith(ep$name, paste0("_", e))), info = e)
    }
    expect_identical(ep$firstCutter[ep$name == "manual_GATC_CTAG"], "GATC")
    expect_identical(ep$firstCutter[ep$name == "manual_GANTC_TTAA"], "GANTC")
})

test_that("every enzyme pair digests the EPOR locus correctly", {
    g <- Biostrings::readDNAStringSet(locus())
    ep <- allEnzymePairs()
    ## the whole 120 kb locus, so 6 bp cutters have sites too
    rois <- data.frame(ROI_name = "centre",
        coordinates = "EPOR_locus:60000-60000")
    fe <- findFragmentEnds(rois, g, ep, minFragWidth = 200,
        distanceTolerated = 59000, verbose = FALSE)
    expect_setequal(unique(fe$RE_pair), ep$name)
    for (i in seq_len(nrow(ep))) {
        f <- fe[fe$RE_pair == ep$name[i]]
        re1 <- Biostrings::DNAString(ep$firstCutter[i])
        re2 <- Biostrings::DNAString(ep$secondCutter[i])
        seqs <- Biostrings::DNAStringSet(f$fe_sequence)
        left <- f$RE1_side == "left"
        n1 <- nchar(ep$firstCutter[i]); n2 <- nchar(ep$secondCutter[i])
        ## RE1 at the RE1 end, RE2 at the other end, as IUPAC matches
        re1End <- ifelse(left, 1L, width(seqs) - n1 + 1L)
        re2End <- ifelse(left, width(seqs) - n2 + 1L, 1L)
        expect_true(all(vapply(seq_along(seqs), function(k)
            Biostrings::isMatchingAt(re1, seqs[[k]], re1End[k],
                fixed = "subject"), logical(1))), info = ep$name[i])
        expect_true(all(vapply(seq_along(seqs), function(k)
            Biostrings::isMatchingAt(re2, seqs[[k]], re2End[k],
                fixed = "subject"), logical(1))), info = ep$name[i])
        expect_true(all(width(f) > 200), info = ep$name[i])
    }
})

test_that("primers are designed with every enzyme pair", {
    skip_if_not(nzchar(findPrimer3()), "primer3_core not available")
    g <- Biostrings::readDNAStringSet(locus())
    ep <- allEnzymePairs()
    rois <- data.frame(ROI_name = "centre",
        coordinates = "EPOR_locus:60000-60000")
    ## 15 kb on each side is the smallest window with fragment ends for
    ## every pair (EcoRI sites are sparse here)
    res <- design4CPrimers(rois, g, enzymePairs = ep,
        distanceTolerated = 15000, verbose = FALSE)
    expect_identical(res$enzymePairs$name, ep$name)
    expect_setequal(colnames(res$enzymePairSummary), ep$name)
    served <- names(which(unlist(res$enzymePairSummary[1, ])))
    expect_setequal(served, ep$name)
    ## each reading primer lies next to its RE1 site
    expect_true(all(res$primers$READING_PRIMER_gap_to_RE1 <= 35))
})
