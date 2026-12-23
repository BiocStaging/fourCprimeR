## Fake primer3_core executables (shell scripts, so not on Windows) to test
## how fourCprimeR reacts to Primer3 failing or being too old.
fakePrimer3 <- function(lines) {
    f <- tempfile("primer3_core_")
    writeLines(c("#!/bin/sh", lines), f)
    Sys.chmod(f, "755")
    f
}

test_that("a failing Primer3 stops with its exit status and messages", {
    skip_on_os("windows")
    p3 <- fakePrimer3(c("echo 'primer3_core: Cannot open settings.txt' >&2",
        "exit 3"))
    input <- tempfile()
    writeLines("SEQUENCE_ID=a", input)
    expect_error(fourCprimeR:::.callPrimer3(p3, "settings.txt", input,
        tempfile()),
        "Primer3 failed \\(exit status 3\\):\n.*Cannot open settings.txt")
    ## without messages on stderr, the exit status alone
    p3 <- fakePrimer3("exit 1")
    expect_error(fourCprimeR:::.callPrimer3(p3, "settings.txt", input,
        tempfile()), "^Primer3 failed \\(exit status 1\\)$")
})

test_that("designPrimers() reports a failing Primer3", {
    skip_on_os("windows")
    p3 <- fakePrimer3(c("if [ \"$1\" = -about ]; then",
        "    echo 'libprimer3 release 2.6.1'; exit 0",
        "fi",
        "echo 'primer3_core: Illegal PRIMER_MIN_TM value: abc' >&2",
        "exit 252"))
    fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
    roiFile <- system.file("extdata", "example_ROIs.txt",
        package = "fourCprimeR")
    fe <- findFragmentEnds(roiFile, fa, defaultEnzymePairs()[1, ],
        verbose = FALSE)
    expect_error(designPrimers(fe, primer3 = p3, verbose = FALSE),
        "Primer3 failed \\(exit status 252\\):\n.*Illegal PRIMER_MIN_TM")
})

test_that("problems with single records are warnings, not errors", {
    out <- c("SEQUENCE_ID=fe1",
        paste("PRIMER_ERROR=SEQUENCE_INCLUDED_REGION length <",
            "min PRIMER_PRODUCT_SIZE_RANGE"),
        "PRIMER_PAIR_NUM_RETURNED=0", "=")
    expect_warning(res <- fourCprimeR:::.parsePrimer3Output(out),
        "could not process fe1: SEQUENCE_INCLUDED_REGION")
    expect_length(res, 0)
})

test_that("old or unknown Primer3 versions give a warning once", {
    skip_on_os("windows")
    old <- fakePrimer3("echo 'primer3 release 1.1.4'")
    expect_identical(fourCprimeR:::.primer3Version(old),
        package_version("1.1.4"))
    expect_warning(v <- fourCprimeR:::.checkPrimer3Version(old),
        "Primer3 1.1.4 found.*needs Primer3 >= 2.5.0")
    expect_identical(v, package_version("1.1.4"))
    ## checked once per session
    expect_silent(fourCprimeR:::.checkPrimer3Version(old))
    current <- fakePrimer3("echo 'libprimer3 release 2.6.1'")
    expect_silent(v <- fourCprimeR:::.checkPrimer3Version(current))
    expect_identical(v, package_version("2.6.1"))
    unknown <- fakePrimer3("echo 'no version here'")
    expect_null(fourCprimeR:::.primer3Version(unknown))
    expect_warning(fourCprimeR:::.checkPrimer3Version(unknown),
        "could not determine the version")
})

test_that("findPrimer3() checks the version of the executable it finds", {
    skip_on_os("windows")
    old <- fakePrimer3("echo 'primer3 release 2.3.7'")
    op <- options(fourCprimeR.primer3 = old)
    env <- Sys.getenv(c("PRIMER3_CORE", "PATH"))
    expect_warning(p <- findPrimer3(), "Primer3 2.3.7 found")
    expect_identical(p, old)
    ## nothing found: no option, no environment variable, not on the PATH
    options(fourCprimeR.primer3 = "")
    Sys.setenv(PRIMER3_CORE = "", PATH = tempfile())
    found <- findPrimer3()
    options(op)
    do.call(Sys.setenv, as.list(env))
    expect_identical(found, "")
})

test_that("attaching the package tells the user if Primer3 is missing", {
    attach <- function() fourCprimeR:::.onAttach(NULL, "fourCprimeR")
    present <- tempfile()
    file.create(present)
    op <- options(fourCprimeR.primer3 = present)
    env <- Sys.getenv(c("PRIMER3_CORE", "PATH"))
    on.exit({
        options(op)
        do.call(Sys.setenv, as.list(env))
    })
    expect_silent(attach())
    options(fourCprimeR.primer3 = "")
    Sys.setenv(PRIMER3_CORE = "", PATH = tempfile())
    expect_message(attach(), "primer3_core was not found",
        class = "packageStartupMessage")
})

test_that("a missing Primer3 is reported", {
    fe <- GenomicRanges::GRanges()
    expect_error(designPrimers(fe, primer3 = ""), "primer3_core not found")
    expect_error(designPrimers(fe, primer3 = tempfile()),
        "primer3_core not found")
})

test_that("the installed Primer3 is recent enough", {
    p3 <- findPrimer3()
    skip_if_not(nzchar(p3), "primer3_core not available")
    expect_true(fourCprimeR:::.primer3Version(p3) >= "2.5.0")
})
