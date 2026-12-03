## A synthetic genome with known RE1 (GATC) and RE2 (CTAG) sites:
## RE1 at 301-304 and 1001-1004; RE2 at 51-54, 601-604 and 1401-1404.
makeGenome <- function() {
    set.seed(1)
    bases <- sample(c("A", "T"), 1500, replace = TRUE)
    s <- paste(bases, collapse = "")
    for (p in c(301, 1001)) substr(s, p, p + 3) <- "GATC"
    for (p in c(51, 601, 1401)) substr(s, p, p + 3) <- "CTAG"
    Biostrings::DNAStringSet(c(toy = s))
}

test_that("fragment ends are found between RE1 and RE2 sites", {
    g <- makeGenome()
    rois <- data.frame(ROI_name = "vp", coordinates = "toy:700-800")
    fe <- findFragmentEnds(rois, g, makeEnzymePairs("D_B", "GATC", "CTAG"),
        minFragWidth = 100, distanceTolerated = 1000, verbose = FALSE)
    got <- paste(start(fe), end(fe), fe$RE1_side)
    expected <- c("51 304 right", "301 604 left", "601 1004 right",
        "1001 1404 left")
    expect_setequal(got, expected)
    expect_identical(fe$fe_id, seq_along(fe))
    expect_true(all(diff(fe$distance_to_ROI) >= 0))
    expect_identical(fe$viewpoint_pos[fe$RE1_side == "left" &
        start(fe) == 301], 305L)
    seqs <- fe$fe_sequence
    left <- fe$RE1_side == "left"
    expect_true(all(startsWith(seqs[left], "GATC")))
    expect_true(all(endsWith(seqs[!left], "GATC")))
})

test_that("short fragment ends are dropped", {
    g <- makeGenome()
    rois <- data.frame(ROI_name = "vp", coordinates = "toy:700-800")
    fe <- findFragmentEnds(rois, g, makeEnzymePairs("D_B", "GATC", "CTAG"),
        minFragWidth = 300, distanceTolerated = 1000, verbose = FALSE)
    expect_true(all(width(fe) > 300))
})

test_that("unknown chromosomes are reported", {
    rois <- data.frame(ROI_name = "vp", coordinates = "chrX:1-10")
    expect_error(findFragmentEnds(rois, makeGenome(), verbose = FALSE),
        "not in genome")
})

test_that("a region with fragment ends on one side only is digested", {
    ## RE1 (GATC) followed by RE2 (CTAG) but no RE2 before any RE1:
    ## only left-side fragment ends exist
    s <- paste0(strrep("A", 50), "GATC", strrep("A", 300), "CTAG",
        strrep("A", 50))
    fe <- fourCprimeR:::.fragmentEndsInSequence(s, "GATC", "CTAG")
    expect_equal(nrow(fe), 1)
    expect_equal(fe$side, "left")
    ## and the reverse: only right-side fragment ends
    s2 <- paste0(strrep("A", 50), "CTAG", strrep("A", 300), "GATC",
        strrep("A", 50))
    fe2 <- fourCprimeR:::.fragmentEndsInSequence(s2, "GATC", "CTAG")
    expect_equal(fe2$side, "right")
})
