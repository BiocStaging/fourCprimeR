#' Illumina adapter tails added to 4C primers
#'
#' The reading primer carries the 3' end of the Illumina TruSeq Read 1
#' adapter, so that sequencing read 1 starts with the gene-specific reading
#' primer. The non-reading primer carries the 3' end of the TruSeq Read 2
#' adapter. A second PCR with universal indexing primers that anneal to
#' these tails completes the library.
#'
#' @return A named character vector with elements `reading` and
#'     `nonreading`. Tails are lower case for readability only.
#' @examples
#' adapterTails()
#' @export
adapterTails <- function() {
    c(reading = "tacacgacgctcttccgatct",
        nonreading = "actggagttcagacgtgtgctcttccgatct")
}

#' Locate the Primer3 executable
#'
#' Looks for `primer3_core` in the `fourCprimeR.primer3` option, the
#' `PRIMER3_CORE` environment variable and the `PATH`. fourCprimeR needs
#' Primer3 2.5.0 or later: if the version found is older, or cannot be
#' determined, `findPrimer3()` warns (once per session for each
#' executable).
#'
#' @return The path to `primer3_core`, or `""` if it cannot be found.
#' @examples
#' findPrimer3()
#' @export
findPrimer3 <- function() {
    path <- .primer3Path()
    if (nzchar(path)) .checkPrimer3Version(path)
    path
}

#' Path to the Primer3 executable, without checking its version
#'
#' @return The path to `primer3_core`, or `""` if it cannot be found.
#' @noRd
.primer3Path <- function() {
    candidates <- c(getOption("fourCprimeR.primer3", ""),
        Sys.getenv("PRIMER3_CORE"), Sys.which("primer3_core"))
    candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
    if (length(candidates)) unname(candidates[1]) else ""
}

#' Tell the user if Primer3 is missing when the package is attached
#'
#' @param libname,pkgname See [base::.onAttach()].
#' @return `NULL`, invisibly.
#' @noRd
.onAttach <- function(libname, pkgname) {
    if (!nzchar(.primer3Path()))
        packageStartupMessage("Warning: primer3_core was not found. ",
            "fourCprimeR needs Primer3 (>= 2.5.0) to design primers.\n",
            "To install it, see ",
            "https://github.com/drierlab/fourCprimeR/blob/devel/INSTALL\n",
            "If it is installed, put it on the PATH or set the PRIMER3_CORE ",
            "environment variable.")
    invisible(NULL)
}

## Versions already checked in this session, by executable path.
.primer3Checked <- new.env(parent = emptyenv())

#' Version of a Primer3 executable
#'
#' @param path Path to `primer3_core`.
#' @return A `package_version`, or `NULL` if `primer3_core -about` does not
#'     report one.
#' @noRd
.primer3Version <- function(path) {
    about <- tempfile(fileext = ".txt")
    on.exit(unlink(about))
    ## written to a file, so a non-zero exit status gives no R warning
    ok <- tryCatch({
        system2(path, "-about", stdout = about, stderr = about)
        TRUE
    }, error = function(e) FALSE)
    out <- if (ok && file.exists(about)) readLines(about, warn = FALSE) else
        character(0)
    m <- regmatches(out, regexpr("[0-9]+\\.[0-9]+(\\.[0-9]+)?", out))
    if (length(m)) package_version(m[1]) else NULL
}

#' Warn if a Primer3 executable is older than fourCprimeR needs
#'
#' Checks each executable once per session.
#' @param path Path to `primer3_core`.
#' @param minimum Oldest supported Primer3 version.
#' @return The version found (a `package_version` or `NULL`), invisibly.
#' @noRd
.checkPrimer3Version <- function(path, minimum = "2.5.0") {
    if (exists(path, envir = .primer3Checked, inherits = FALSE))
        return(invisible(get(path, envir = .primer3Checked)))
    v <- .primer3Version(path)
    assign(path, v, envir = .primer3Checked)
    if (is.null(v)) {
        warning("could not determine the version of Primer3 at ", path,
            "; fourCprimeR needs Primer3 >= ", minimum, call. = FALSE)
    } else if (v < minimum) {
        warning("Primer3 ", v, " found at ", path, "; fourCprimeR needs ",
            "Primer3 >= ", minimum, ", and older versions may fail or give ",
            "different primers", call. = FALSE)
    }
    invisible(v)
}

#' Design reading and non-reading primers with Primer3
#'
#' Runs Primer3 once on all fragment ends. The reading primer is placed
#' within `distanceReading` bp of the first-cutter (RE1) site and the
#' non-reading primer within `distanceNonreading` bp of the second-cutter
#' (RE2) site; both point out of the fragment (inverse PCR).
#'
#' @section Primer3 settings:
#' The default settings file, `primer3_settings.txt`, is derived from
#' `settings_files/p3_th_settings.txt` in the Primer3 source
#' (<https://github.com/primer3-org/primer3>), which is distributed under
#' the GPL-2.0 license. Its comments were rewritten and some values changed
#' for 4C-seq; the header of the file lists the changes.
#'
#' @references
#' Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M,
#' Rozen SG (2012). Primer3 - new capabilities and interfaces. *Nucleic
#' Acids Research* 40(15):e115. \doi{10.1093/nar/gks596}
#'
#' Koressaar T, Remm M (2007). Enhancements and modifications of primer
#' design program Primer3. *Bioinformatics* 23(10):1289-1291.
#' \doi{10.1093/bioinformatics/btm091}
#'
#' @param fragEnds A `GRanges` of fragment ends from [findFragmentEnds()].
#' @param distanceReading Maximum distance (bp) of the reading primer from
#'     the RE1 end of the fragment.
#' @param distanceNonreading Maximum distance (bp) of the non-reading primer
#'     from the RE2 end of the fragment.
#' @param tmRange Numeric vector of length 3: minimum, optimal and maximum
#'     primer melting temperature (gene-specific part only).
#' @param maxTmDifference Maximum Tm difference within a primer pair.
#' @param primer3 Path to the `primer3_core` executable.
#' @param settingsFile Primer3 settings file. Defaults to the file shipped
#'     with the package, which is derived from a Primer3 settings file (see
#'     the section on Primer3 settings in [designPrimers()]).
#' @param tails Adapter tails, see [adapterTails()].
#' @param readingPrimerAtRE1 Where the reading primer may end. `"force"`:
#'     its 3' end must include the whole RE1 site, so reads go straight from
#'     the primer into the captured fragment (the classic design; best for
#'     short reads). `"free"`: it may end anywhere within `distanceReading`
#'     nt of RE1, which gives Primer3 more freedom to meet the Tm and
#'     dimer constraints at the cost of up to `distanceReading` nt of each
#'     read. `"prefer"` (default): force where Primer3 finds an acceptable
#'     pair, otherwise fall back to the window.
#' @param verbose Logical; print progress messages.
#'
#' @return A `DataFrame` with one row per primer pair. Key columns:
#'     `primer_name`, `READING_PRIMER_SEQUENCE`,
#'     `READING_PRIMER_SEQUENCE_WITH_OVERHANG`, `NONREADING_PRIMER_SEQUENCE`,
#'     `NONREADING_PRIMER_SEQUENCE_WITH_OVERHANG` (all 5'->3', ready to
#'     order), `ROI_name`, `RE_pair`, `fe_name`, `pair_rank`,
#'     `reading_primer_mode` (`"ends_at_RE1"` or `"window"`),
#'     `READING_PRIMER_gap_to_RE1` (nt between the primer's 3' end and the
#'     RE1 site), the Primer3 statistics of each primer and genomic
#'     coordinates of both primers.
#'
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' fe <- findFragmentEnds(roiFile, fa, verbose = FALSE)
#' if (nzchar(findPrimer3())) {
#'     primers <- designPrimers(fe)
#'     head(primers[, 1:5])
#' }
#'
#' @export
designPrimers <- function(fragEnds, distanceReading = 35,
    distanceNonreading = 50, tmRange = c(50, 55, 65), maxTmDifference = 5,
    primer3 = findPrimer3(), settingsFile = system.file("extdata",
        "primer3_settings.txt", package = "fourCprimeR"),
    tails = adapterTails(), readingPrimerAtRE1 = c("prefer", "force", "free"),
    verbose = TRUE) {
    .toDataFrame(.design(fragEnds, distanceReading, distanceNonreading,
        tmRange, maxTmDifference, primer3, settingsFile, tails,
        readingPrimerAtRE1, verbose))
}

#' The work of designPrimers(), returning a data.frame
#'
#' @param fragEnds,distanceReading,distanceNonreading,tmRange See
#'     [designPrimers()].
#' @param maxTmDifference,primer3,settingsFile,tails See [designPrimers()].
#' @param readingPrimerAtRE1,verbose See [designPrimers()].
#' @return A `data.frame` with one row per primer pair.
#' @noRd
.design <- function(fragEnds, distanceReading, distanceNonreading, tmRange,
    maxTmDifference, primer3, settingsFile, tails, readingPrimerAtRE1,
    verbose) {
    readingPrimerAtRE1 <- match.arg(readingPrimerAtRE1,
        c("prefer", "force", "free"))
    .designPrimers(fragEnds, distanceReading, distanceNonreading, tmRange,
        maxTmDifference, primer3, settingsFile, tails, readingPrimerAtRE1,
        verbose)
}

#' Design reading and non-reading primers
#'
#' Does the work of [designPrimers()], with `readingPrimerAtRE1` already
#' matched. With `mask = TRUE`, Primer3 rejects primers whose 3' end falls on
#' a lower-case base of `fe_sequence` (PRIMER_LOWERCASE_MASKING); see
#' `.maskNonUnique()`.
#' @param fragEnds,distanceReading,distanceNonreading,tmRange See
#'     [designPrimers()].
#' @param maxTmDifference,primer3,settingsFile,tails See [designPrimers()].
#' @param readingPrimerAtRE1,verbose See [designPrimers()].
#' @param mask Logical; use Primer3 lower-case masking.
#' @return A primer table as described in [designPrimers()].
#' @noRd
.designPrimers <- function(fragEnds, distanceReading, distanceNonreading,
    tmRange, maxTmDifference, primer3, settingsFile, tails,
    readingPrimerAtRE1, verbose, mask = FALSE) {
    if (!nzchar(primer3) || !file.exists(primer3))
        stop("primer3_core not found; install Primer3 (>= 2.5.0) and put it ",
            "on the PATH or pass its location with 'primer3'")
    .checkPrimer3Version(primer3)
    if (length(tmRange) != 3) stop("'tmRange' must have length 3")
    run <- function(fe, force) .runPrimer3(fe, distanceReading,
        distanceNonreading, tmRange, maxTmDifference, primer3, settingsFile,
        tails, force, verbose, mask)
    if (readingPrimerAtRE1 == "free") return(run(fragEnds, FALSE))
    forced <- run(fragEnds, TRUE)
    if (readingPrimerAtRE1 == "force") return(forced)
    rest <- fragEnds[!fragEnds$fe_name %in% forced$fe_name]
    if (verbose && length(rest))
        message(length(rest), " fragment ends have no primer ending at RE1; ",
            "searching the ", distanceReading, " bp window instead")
    res <- .rbindFill(list(forced, run(rest, FALSE)))
    rownames(res) <- NULL
    res
}

#' Run Primer3 once on a set of fragment ends
#' @param fragEnds,distanceReading,distanceNonreading,tmRange See
#'     [designPrimers()].
#' @param maxTmDifference,primer3,settingsFile,tails See [designPrimers()].
#' @param forceRE1 Logical; the reading primer must end with the RE1 site.
#' @param verbose Logical; print progress messages.
#' @param mask Logical; use Primer3 lower-case masking.
#' @return A primer table with column `reading_primer_mode`; empty if no
#'     primers were found.
#' @noRd
.runPrimer3 <- function(fragEnds, distanceReading, distanceNonreading,
    tmRange, maxTmDifference, primer3, settingsFile, tails, forceRE1,
    verbose, mask = FALSE) {
    if (length(fragEnds) == 0) return(.emptyPrimerTable())
    input <- tempfile(fileext = ".txt")
    output <- tempfile(fileext = ".txt")
    on.exit(unlink(c(input, output)))
    records <- .primer3Records(fragEnds, distanceReading, distanceNonreading,
        tmRange, maxTmDifference, forceRE1, mask)
    records <- records[!vapply(records, is.null, logical(1))]
    if (length(records) == 0) return(.emptyPrimerTable())
    writeLines(unlist(records), input)
    if (verbose) message("Running Primer3 on ", length(records),
        " fragment ends", if (forceRE1) " (reading primer ending at RE1)")
    .callPrimer3(primer3, settingsFile, input, output)
    raw <- .parsePrimer3Output(readLines(output))
    tabs <- lapply(names(raw), function(id)
        .orientPrimers(raw[[id]], fragEnds[id], tails, distanceReading,
            distanceNonreading))
    tabs <- tabs[!vapply(tabs, is.null, logical(1))]
    if (length(tabs) == 0) return(.emptyPrimerTable())
    res <- .rbindFill(tabs)
    res$reading_primer_mode <- if (forceRE1) "ends_at_RE1" else "window"
    rownames(res) <- NULL
    res
}

#' Run primer3_core on a Boulder-IO input file
#'
#' Writes Primer3's output to `output`. Problems with single records are
#' reported by Primer3 in the output (`PRIMER_ERROR`) and turned into
#' warnings by `.parsePrimer3Output()`; a non-zero exit status means
#' Primer3 failed as a whole, and becomes an error that includes Primer3's
#' messages on stderr.
#' @param primer3 Path to `primer3_core`.
#' @param settingsFile Primer3 settings file.
#' @param input,output Paths of the input and output files.
#' @return `NULL`, invisibly; called for its side effect.
#' @noRd
.callPrimer3 <- function(primer3, settingsFile, input, output) {
    errFile <- tempfile(fileext = ".txt")
    on.exit(unlink(errFile))
    status <- system2(primer3, c("--p3_settings_file",
        shQuote(settingsFile), shQuote(input)), stdout = output,
        stderr = errFile)
    if (!identical(as.integer(status), 0L)) {
        err <- if (file.exists(errFile)) readLines(errFile, warn = FALSE)
        err <- err[nzchar(trimws(err))]
        stop("Primer3 failed (exit status ", status, ")",
            if (length(err)) paste0(":\n", paste(err, collapse = "\n")),
            call. = FALSE)
    }
    invisible(NULL)
}

## Primer3 sees each fragment end as the 4C circle joins it: the RE2-end
## part, a spacer of Ns, then the RE1-end part (or the mirror image). The two
## outward 4C primers then form an ordinary Primer3 pair across the spacer,
## so Primer3 scores the oligos that are ordered, not their complements.
## Primer3 LEFT is the primer at the right end of the fragment end (plus
## strand), Primer3 RIGHT the primer at its left end (minus strand).
.spacerLength <- 100L

#' Build Primer3 Boulder-IO input records for fragment ends
#'
#' Each template is the fragment end rotated around a spacer of Ns, as
#' described above `.spacerLength`.
#' @param fragEnds A `GRanges` of fragment ends.
#' @param distanceReading,distanceNonreading,tmRange,maxTmDifference See
#'     [designPrimers()].
#' @param forceRE1 Logical; the reading primer must end with the RE1 site.
#' @param mask Logical; use Primer3 lower-case masking.
#' @return A list with one character vector of Boulder-IO lines per fragment
#'     end; `NULL` for fragment ends too short for both primer windows.
#' @noRd
.primer3Records <- function(fragEnds, distanceReading, distanceNonreading,
    tmRange, maxTmDifference, forceRE1 = FALSE, mask = FALSE) {
    lapply(seq_along(fragEnds), function(i) {
        left <- fragEnds$RE1_side[i] == "left"
        w <- width(fragEnds)[i]
        leftWin <- if (left) distanceReading else distanceNonreading
        rightWin <- if (left) distanceNonreading else distanceReading
        if (w - leftWin - rightWin < 1) return(NULL)
        fs <- fragEnds$fe_sequence[i]
        part1 <- substr(fs, leftWin + 1, w)
        part2 <- substr(fs, 1, leftWin)
        n1 <- nchar(part1)
        rightStart <- n1 + .spacerLength + 1
        okRegions <- paste(n1 - rightWin + 1, rightWin, rightStart, leftWin,
            sep = ",")
        ## the reading primer ends with the complete RE1 site when its 3' end
        ## is the outer base of the fragment end (fragment ends start and end
        ## with the full RE site). PRIMER_PICK_ANYWAY=0 keeps forced primers
        ## within all constraints.
        force <- if (!forceRE1) character(0) else c("PRIMER_PICK_ANYWAY=0",
            if (left) paste0("SEQUENCE_FORCE_RIGHT_END=", rightStart) else
                paste0("SEQUENCE_FORCE_LEFT_END=", n1))
        c(paste0("SEQUENCE_ID=", fragEnds$fe_name[i]), force,
            if (mask) "PRIMER_LOWERCASE_MASKING=1",
            paste0("SEQUENCE_TEMPLATE=", part1,
                strrep("N", .spacerLength), part2),
            "PRIMER_PICK_LEFT_PRIMER=1", "PRIMER_PICK_INTERNAL_OLIGO=0",
            "PRIMER_PICK_RIGHT_PRIMER=1", "PRIMER_EXPLAIN_FLAG=1",
            paste0("PRIMER_PAIR_MAX_DIFF_TM=", maxTmDifference),
            paste0("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST=", okRegions),
            paste0("PRIMER_MIN_TM=", tmRange[1]),
            paste0("PRIMER_OPT_TM=", tmRange[2]),
            paste0("PRIMER_MAX_TM=", tmRange[3]),
            paste0("PRIMER_PRODUCT_SIZE_RANGE=", .spacerLength, "-",
                nchar(fs) + .spacerLength), "=")
    })
}

#' Parse Primer3 Boulder-IO output
#'
#' Splits the output into one data.frame per sequence id, with one row per
#' returned primer pair and Primer3 tag names as columns. Records with a
#' `PRIMER_ERROR` give a warning.
#' @param lines Lines of Primer3 output.
#' @return A named list of `data.frame`s; sequences without primer pairs are
#'     left out.
#' @noRd
.parsePrimer3Output <- function(lines) {
    recordEnd <- which(lines == "=")
    starts <- c(1, head(recordEnd, -1) + 1)
    out <- lapply(seq_along(recordEnd), function(k) {
        rec <- lines[seq.int(starts[k], length.out = recordEnd[k] - starts[k])]
        keys <- sub("=.*$", "", rec)
        vals <- setNames(sub("^[^=]*=", "", rec), keys)
        problem <- vals["PRIMER_ERROR"]
        if (!is.na(problem))
            warning("Primer3 could not process ", vals["SEQUENCE_ID"], ": ",
                problem, call. = FALSE)
        n <- vals["PRIMER_PAIR_NUM_RETURNED"]
        if (is.na(n) || !grepl("^[0-9]+$", n) || n == "0") return(NULL)
        n <- as.integer(n)
        rows <- lapply(seq_len(n) - 1, .primerPairFields, vals = vals)
        .rbindFill(rows)
    })
    names(out) <- vapply(seq_along(recordEnd), function(k) {
        rec <- lines[starts[k]:recordEnd[k]]
        sub("^SEQUENCE_ID=", "", grep("^SEQUENCE_ID=", rec, value = TRUE)[1])
    }, character(1))
    out[!vapply(out, is.null, logical(1))]
}

#' Extract one primer pair from a parsed Primer3 record
#' @param i Zero-based index of the primer pair.
#' @param vals Named character vector of the record's Primer3 tags.
#' @return A one-row `data.frame` with `pair_rank`, the primer sequences,
#'     positions and lengths, and the pair's other Primer3 tags (numbers
#'     converted to numeric) with the index removed from their names.
#' @noRd
.primerPairFields <- function(i, vals) {
    pat <- sprintf("^PRIMER_(LEFT|RIGHT|PAIR)_%d(_|$)", i)
    v <- vals[grepl(pat, names(vals))]
    names(v) <- sub(sprintf("_%d(_|$)", i), "\\1", names(v))
    names(v) <- sub("_$", "", names(v))
    left <- as.numeric(strsplit(v[["PRIMER_LEFT"]], ",")[[1]])
    right <- as.numeric(strsplit(v[["PRIMER_RIGHT"]], ",")[[1]])
    seqCols <- c("PRIMER_LEFT_SEQUENCE", "PRIMER_RIGHT_SEQUENCE")
    other <- v[setdiff(names(v), c(seqCols, "PRIMER_LEFT", "PRIMER_RIGHT"))]
    numberPattern <- "^-?[0-9.]+([eE][-+]?[0-9]+)?$"
    other <- lapply(other, function(x)
        if (grepl(numberPattern, x)) as.numeric(x) else x)
    data.frame(pair_rank = i + 1,
        PRIMER_LEFT_SEQUENCE = v[["PRIMER_LEFT_SEQUENCE"]],
        PRIMER_RIGHT_SEQUENCE = v[["PRIMER_RIGHT_SEQUENCE"]],
        PRIMER_LEFT_pos = left[1], PRIMER_LEFT_len = left[2],
        PRIMER_RIGHT_pos = right[1], PRIMER_RIGHT_len = right[2],
        as.data.frame(other, stringsAsFactors = FALSE),
        stringsAsFactors = FALSE)
}

#' Row-bind data.frames with different columns
#'
#' Missing columns are filled with `NA`; empty inputs are skipped.
#' @param dfs A list of `data.frame`s (elements may be `NULL`).
#' @return A `data.frame`, or an empty primer table if all inputs are empty.
#' @noRd
.rbindFill <- function(dfs) {
    ## skip empty results (NULL, list() or a data.frame without rows)
    full <- Filter(function(d) is.data.frame(d) && nrow(d) > 0, dfs)
    if (length(full) == 0) return(.emptyPrimerTable())
    dfs <- full
    cols <- unique(unlist(lapply(dfs, names)))
    dfs <- lapply(dfs, function(d) {
        d[setdiff(cols, names(d))] <- NA
        d[cols]
    })
    do.call(rbind, dfs)
}

#' Reverse complement of DNA sequences
#' @param x Character vector of DNA sequences.
#' @return A character vector.
#' @noRd
.revComp <- function(x) {
    as.character(reverseComplement(DNAStringSet(x)))
}

#' Convert Primer3 left/right primers into reading/non-reading primers
#'
#' Primer3 positions are on the rotated template (see `.primer3Records()`);
#' `_pos` columns are converted to fragment-end coordinates: the 3' end of
#' the primer at the left end of the fragment end, and the 3' end of the
#' primer at its right end. Genomic coordinates, the gap to RE1 and the
#' sequences with adapter tails are added. The sequences are the oligos to
#' order.
#' @param df Primer pairs of one fragment end from `.parsePrimer3Output()`.
#' @param fe The fragment end, a length-1 `GRanges`.
#' @param tails Adapter tails, see [adapterTails()].
#' @param distanceReading,distanceNonreading See [designPrimers()].
#' @return A primer table as described in [designPrimers()].
#' @noRd
.orientPrimers <- function(df, fe, tails, distanceReading,
    distanceNonreading) {
    re1Left <- fe$RE1_side == "left"
    w <- width(fe)
    leftWin <- if (re1Left) distanceReading else distanceNonreading
    n1 <- w - leftWin
    ## Primer3 LEFT lies in part 1 (fragment positions leftWin + 1 to w);
    ## its 3' end is its last base
    df$PRIMER_LEFT_pos <- df$PRIMER_LEFT_pos + df$PRIMER_LEFT_len - 1 +
        leftWin
    ## Primer3 RIGHT is reported by its 5' end; it lies in part 2
    ## (fragment positions 1 to leftWin) and its 3' end is its first base
    df$PRIMER_RIGHT_pos <- df$PRIMER_RIGHT_pos - df$PRIMER_RIGHT_len + 1 -
        n1 - .spacerLength
    shift <- start(fe) - 1
    df$chrom <- as.character(seqnames(fe))
    df$PRIMER_LEFT_START_coord <- df$PRIMER_LEFT_pos - df$PRIMER_LEFT_len +
        1 + shift
    df$PRIMER_LEFT_END_coord <- df$PRIMER_LEFT_pos + shift
    df$PRIMER_LEFT_strand <- "+"
    df$PRIMER_RIGHT_START_coord <- df$PRIMER_RIGHT_pos + shift
    df$PRIMER_RIGHT_END_coord <- df$PRIMER_RIGHT_pos + df$PRIMER_RIGHT_len -
        1 + shift
    df$PRIMER_RIGHT_strand <- "-"
    df$READING_PRIMER_gap_to_RE1 <- if (re1Left) df$PRIMER_RIGHT_pos - 1 else
        w - df$PRIMER_LEFT_pos
    reading <- if (re1Left) "PRIMER_RIGHT_" else "PRIMER_LEFT_"
    nonreading <- if (re1Left) "PRIMER_LEFT_" else "PRIMER_RIGHT_"
    names(df) <- sub(paste0("^", reading), "READING_PRIMER_", names(df))
    names(df) <- sub(paste0("^", nonreading), "NONREADING_PRIMER_",
        names(df))
    rd <- toupper(df$READING_PRIMER_SEQUENCE)
    nr <- toupper(df$NONREADING_PRIMER_SEQUENCE)
    df$READING_PRIMER_SEQUENCE <- NULL
    df$NONREADING_PRIMER_SEQUENCE <- NULL
    front <- data.frame(
        primer_name = paste(fe$fe_name, df$pair_rank, sep = "_primer_"),
        READING_PRIMER_SEQUENCE = rd,
        READING_PRIMER_SEQUENCE_WITH_OVERHANG = paste0(tails[["reading"]], rd),
        NONREADING_PRIMER_SEQUENCE = nr,
        NONREADING_PRIMER_SEQUENCE_WITH_OVERHANG =
            paste0(tails[["nonreading"]], nr),
        ROI_name = fe$ROI, RE_pair = fe$RE_pair, fe_name = fe$fe_name,
        stringsAsFactors = FALSE)
    cbind(front, df)
}

#' A primer table without rows
#' @return A `data.frame` with the key primer table columns and no rows.
#' @noRd
.emptyPrimerTable <- function() {
    data.frame(primer_name = character(0),
        READING_PRIMER_SEQUENCE = character(0),
        READING_PRIMER_SEQUENCE_WITH_OVERHANG = character(0),
        NONREADING_PRIMER_SEQUENCE = character(0),
        NONREADING_PRIMER_SEQUENCE_WITH_OVERHANG = character(0),
        ROI_name = character(0), RE_pair = character(0),
        fe_name = character(0), stringsAsFactors = FALSE)
}

#' Genomic locations of designed primers
#'
#' @param primers A primer table from [designPrimers()].
#' @return A `GRanges` with one range per primer (reading primers named
#'     `<primer_name>_R`, non-reading primers `<primer_name>_nR`) and
#'     metadata columns `primer_name`, `primer_type`, `sequence` and
#'     `sequence_with_overhang`.
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' if (nzchar(findPrimer3())) {
#'     fe <- findFragmentEnds(roiFile, fa, verbose = FALSE)
#'     primerRanges(designPrimers(fe, verbose = FALSE))
#' }
#' @export
primerRanges <- function(primers) {
    mk <- function(type, suffix) {
        p <- function(x) primers[[paste0(toupper(type), "_PRIMER_", x)]]
        if (nrow(primers) == 0) return(GRanges())
        gr <- GRanges(primers$chrom, IRanges(p("START_coord"), p("END_coord")),
            strand = p("strand"))
        mcols(gr) <- S4Vectors::DataFrame(
            primer_name = paste(primers$primer_name, suffix, sep = "_"),
            primer_type = type, sequence = p("SEQUENCE"),
            sequence_with_overhang = p("SEQUENCE_WITH_OVERHANG"))
        names(gr) <- gr$primer_name
        gr
    }
    c(mk("reading", "R"), mk("nonreading", "nR"))
}
