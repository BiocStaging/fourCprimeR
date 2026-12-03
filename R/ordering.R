#' Choose the primers to order
#'
#' Picks one enzyme pair for all regions of interest (ROIs) and, for each
#' ROI, the primer pair to order, and the same for the next-best enzyme
#' pair(s) as a second choice.
#'
#' Fragment ends are ranked by distance to the ROI, then by Primer3 pair
#' penalty. Unless `enzymePair` is given, enzyme pairs are ranked by the
#' number of ROIs they cover, then by the total distance of the chosen
#' viewpoints from their ROIs, then by the total pair penalty. When the
#' primers were checked with [checkPrimerSpecificity()], primer pairs unique
#' in the genome are ranked before the others, and enzyme pairs are ranked
#' first by the number of ROIs they cover with unique primer pairs.
#'
#' @param result The output of [design4CPrimers()].
#' @param enzymePair Optional name of the enzyme pair to use.
#' @param nBackup Number of backup primer pairs to list per ROI.
#' @param nEnzymePairs Number of enzyme pairs to choose primers for
#'     (default 2): the chosen pair and the next ones in the ranking, each
#'     needing its own 4C template. Ordering both gives a second template
#'     to fall back on if the first enzyme pair fails.
#'
#' @return A list with the chosen enzyme pair (`enzymePair`, `firstCutter`,
#'     `secondCutter`, `choice`), the enzyme pair ranking (`ranking`), the
#'     selected primer pairs (`selected`, one row per covered ROI, including
#'     `expected_read_start`), the backup pairs (`backups`), the ROIs not
#'     covered (`uncovered`), their best alternatives (`alternatives`), and
#'     `additional`: a list with, for each further enzyme pair, its
#'     `enzymePair`, `firstCutter`, `secondCutter`, `selected` and
#'     `uncovered`.
#'
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' if (nzchar(findPrimer3())) {
#'     res <- design4CPrimers(roiFile, fa, verbose = FALSE)
#'     sel <- selectPrimersToOrder(res)
#'     sel$ranking
#'     sel$selected[, c("ROI_name", "READING_PRIMER_SEQUENCE_WITH_OVERHANG")]
#'     sel$additional[[1]]$enzymePair
#' }
#'
#' @export
selectPrimersToOrder <- function(result, enzymePair = NULL, nBackup = 2,
    nEnzymePairs = 2) {
    if (nrow(result$primers) == 0) stop("no primers to choose from")
    stopifnot(nEnzymePairs >= 1)
    ranked <- .rankPrimers(result$primers, result$fragmentEnds)
    best <- ranked[ranked$rank_within_ROI == 1, , drop = FALSE]
    ranking <- .rankEnzymePairs(best)
    choice <- "automatic"
    if (is.null(enzymePair)) {
        enzymePair <- ranking$RE_pair[1]
    } else {
        if (!enzymePair %in% ranking$RE_pair)
            stop("enzyme pair '", enzymePair, "' has no primers for any ROI; ",
                "available: ", paste(ranking$RE_pair, collapse = ", "))
        choice <- "user-specified"
    }
    roiNames <- names(result$rois)
    main <- .selectForPair(ranked, enzymePair, roiNames, nBackup,
        result$enzymePairs)
    alternatives <- best[best$ROI_name %in% main$uncovered, , drop = FALSE]
    altNotUnique <- if ("primer_pair_unique" %in% names(alternatives))
        !alternatives$primer_pair_unique else logical(nrow(alternatives))
    alternatives <- alternatives[order(alternatives$ROI_name, altNotUnique,
        alternatives$distance_to_ROI, alternatives$PRIMER_PAIR_PENALTY), ,
        drop = FALSE]
    others <- head(setdiff(ranking$RE_pair, enzymePair), nEnzymePairs - 1)
    additional <- lapply(others, function(p) .selectForPair(ranked, p,
        roiNames, 0, result$enzymePairs)[c("enzymePair", "firstCutter",
        "secondCutter", "selected", "uncovered")])
    c(main[c("enzymePair", "firstCutter", "secondCutter")],
        list(choice = choice, ranking = ranking),
        main[c("selected", "backups", "uncovered")],
        list(alternatives = .dropRownames(alternatives),
            additional = additional))
}

## Primer pairs to order for one enzyme pair: the best pair per ROI and up
## to nBackup backups.
.selectForPair <- function(ranked, enzymePair, roiNames, nBackup,
    enzymePairs) {
    chosen <- ranked[ranked$RE_pair == enzymePair, , drop = FALSE]
    selected <- chosen[chosen$rank_within_ROI == 1, , drop = FALSE]
    selected <- selected[order(match(selected$ROI_name, roiNames)), ,
        drop = FALSE]
    selected$expected_read_start <- .expectedReadStart(selected)
    backups <- chosen[chosen$rank_within_ROI > 1 &
        chosen$rank_within_ROI <= nBackup + 1, , drop = FALSE]
    backups <- backups[order(match(backups$ROI_name, roiNames),
        backups$rank_within_ROI), , drop = FALSE]
    pair <- enzymePairs[enzymePairs$name == enzymePair, ]
    list(enzymePair = enzymePair, firstCutter = pair$firstCutter,
        secondCutter = pair$secondCutter, selected = .dropRownames(selected),
        backups = .dropRownames(backups),
        uncovered = setdiff(roiNames, selected$ROI_name))
}

.dropRownames <- function(df) {
    rownames(df) <- NULL
    df
}

.rankPrimers <- function(primers, fragEnds) {
    fe <- as.data.frame(mcols(fragEnds)[, c("fe_name", "RE1_side",
        "distance_to_ROI", "frag_width", "viewpoint_pos", "fe_sequence")])
    fe$fe_chr <- as.character(seqnames(fragEnds))
    fe$fe_start <- start(fragEnds)
    fe$fe_end <- end(fragEnds)
    ranked <- merge(primers, fe, by = "fe_name", sort = FALSE)
    notUnique <- if ("primer_pair_unique" %in% names(ranked))
        !ranked$primer_pair_unique else logical(nrow(ranked))
    ranked <- ranked[order(ranked$ROI_name, ranked$RE_pair, notUnique,
        ranked$distance_to_ROI, ranked$PRIMER_PAIR_PENALTY), , drop = FALSE]
    grp <- paste(ranked$ROI_name, ranked$RE_pair)
    ranked$rank_within_ROI <- stats::ave(seq_along(grp), grp,
        FUN = seq_along)
    ranked
}

.rankEnzymePairs <- function(best) {
    pairs <- unique(best$RE_pair)
    ranking <- data.frame(RE_pair = pairs,
        n_ROIs_covered = vapply(pairs, function(p)
            sum(best$RE_pair == p), numeric(1)),
        total_viewpoint_distance = vapply(pairs, function(p)
            sum(best$distance_to_ROI[best$RE_pair == p]), numeric(1)),
        max_viewpoint_distance = vapply(pairs, function(p)
            max(best$distance_to_ROI[best$RE_pair == p]), numeric(1)),
        total_pair_penalty = vapply(pairs, function(p)
            round(sum(best$PRIMER_PAIR_PENALTY[best$RE_pair == p]), 3),
            numeric(1)),
        stringsAsFactors = FALSE)
    if ("primer_pair_unique" %in% names(best)) {
        ranking$n_ROIs_unique <- vapply(pairs, function(p)
            sum(best$RE_pair == p & best$primer_pair_unique), numeric(1))
        ranking <- ranking[, c(1, ncol(ranking), 2:(ncol(ranking) - 1))]
        ranking <- ranking[order(-ranking$n_ROIs_unique,
            -ranking$n_ROIs_covered, ranking$total_viewpoint_distance,
            ranking$total_pair_penalty), ]
    } else ranking <- ranking[order(-ranking$n_ROIs_covered,
        ranking$total_viewpoint_distance, ranking$total_pair_penalty), ]
    .dropRownames(ranking)
}

## Read 1 starts with the reading primer and continues to the RE1 site.
.expectedReadStart <- function(sel) {
    vapply(seq_len(nrow(sel)), function(i) {
        s <- sel$fe_sequence[i]
        pos <- sel$READING_PRIMER_pos[i]
        len <- sel$READING_PRIMER_len[i]
        if (sel$RE1_side[i] == "left")
            .revComp(substr(s, 1, pos + len - 1))
        else substr(s, pos - len + 1, nchar(s))
    }, character(1))
}

#' Write primer ordering instructions
#'
#' Writes a human-readable text file that explains exactly which reading and
#' non-reading oligos to order (with adapter tails), and a tab-separated
#' order sheet with the same oligos.
#'
#' @param selection The output of [selectPrimersToOrder()].
#' @param textFile Path of the text file to write.
#' @param tableFile Path of the tab-separated order sheet to write.
#' @param parameters Optional named list of run parameters to record.
#' @param tails Adapter tails, see [adapterTails()].
#' @return Invisibly, the order sheet as a `data.frame`.
#' @examples
#' fa <- system.file("extdata", "EPOR_locus.fa.gz", package = "fourCprimeR")
#' roiFile <- system.file("extdata", "example_ROIs.txt",
#'     package = "fourCprimeR")
#' if (nzchar(findPrimer3())) {
#'     res <- design4CPrimers(roiFile, fa, verbose = FALSE)
#'     sel <- selectPrimersToOrder(res)
#'     txt <- tempfile(fileext = ".txt")
#'     sheet <- writeOrderingFiles(sel, txt, tempfile(fileext = ".tsv"))
#'     cat(head(readLines(txt), 40), sep = "\n")
#' }
#' @export
writeOrderingFiles <- function(selection, textFile, tableFile,
    parameters = list(), tails = adapterTails()) {
    lines <- c(.orderingIntro(tails), .orderingEnzymes(selection, parameters),
        .orderingPrimers(selection$selected, selection$enzymePair, 1,
            length(selection$additional) > 0),
        .orderingUncovered(selection), .orderingBackups(selection$backups),
        unlist(lapply(seq_along(selection$additional), function(k)
            .orderingAdditional(selection$additional[[k]], k + 1))), "",
        paste("A tab-separated order sheet with the same oligos is in:",
            basename(tableFile)))
    writeLines(lines, textFile)
    sheet <- .orderSheet(selection)
    write.table(sheet, tableFile, sep = "\t", quote = FALSE,
        row.names = FALSE)
    invisible(sheet)
}

.rule <- function(ch = "=") strrep(ch, 78)

.formatTable <- function(df) {
    m <- rbind(names(df), as.matrix(format(df)))
    w <- apply(nchar(m), 2, max)
    apply(m, 1, function(r)
        paste(mapply(formatC, r, width = w), collapse = "  "))
}

.orderingIntro <- function(tails) {
    c("4C-seq PRIMER ORDERING INSTRUCTIONS",
        paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        .rule(), "", "HOW TO READ THIS FILE",
        "- Every viewpoint needs TWO oligos: a READING and a NON-READING",
        "  primer.",
        "- Order the 'ORDER' sequence exactly as written, 5'->3', as one",
        "  standard unmodified oligo. Lowercase = Illumina adapter tail,",
        "  UPPERCASE = genomic (gene-specific) part. Case is for readability",
        "  only - it is NOT a modification.",
        "- READING primer: sits next to the first-cutter (RE1) site and points",
        "  OUT of the viewpoint fragment through RE1. Its tail",
        sprintf("  (%s) is the 3' end of the TruSeq Read 1",
            tails[["reading"]]),
        "  adapter, so Illumina read 1 starts with the gene-specific reading",
        "  primer, then reads through RE1 into the captured (ligated)",
        "  fragment.",
        "- NON-READING primer: sits next to the second-cutter (RE2) site of",
        "  the same fragment and points OUT through RE2. Its tail",
        sprintf("  (%s) is the 3' end of the TruSeq", tails[["nonreading"]]),
        "  Read 2 adapter.",
        "- The two primers face away from each other on the reference genome;",
        "  they only amplify after 4C circularisation (inverse PCR).",
        "- A second PCR with universal Illumina P5/P7 indexing primers that",
        "  anneal to these tails completes the library.",
        "- All viewpoints in one PRIMERS TO ORDER section use the SAME",
        "  restriction enzymes, so one 4C template (RE1 digestion, ligation,",
        "  RE2 digestion, ligation) serves all of them. A second section, if",
        "  present, gives primers for the next-best enzyme pair, which needs",
        "  its own 4C template made with those enzymes.", "")
}

.orderingEnzymes <- function(selection, parameters) {
    n <- nrow(selection$selected)
    out <- c(.rule(), "RESTRICTION ENZYMES TO USE", .rule("-"),
        sprintf("Enzyme pair: %s (%s choice)", selection$enzymePair,
            selection$choice),
        sprintf("  First cutter  (RE1, reading-primer side):     %s",
            selection$firstCutter),
        sprintf("  Second cutter (RE2, non-reading-primer side): %s",
            selection$secondCutter),
        sprintf("Viewpoints covered: %d of %d", n,
            n + length(selection$uncovered)),
        vapply(seq_along(selection$additional), function(k) {
            a <- selection$additional[[k]]
            sprintf("Choice %d (separate template): %s, covers %d of %d", k + 1,
                a$enzymePair, nrow(a$selected),
                nrow(a$selected) + length(a$uncovered))
        }, character(1)), "",
        if ("n_ROIs_unique" %in% names(selection$ranking)) c(
            "Enzyme pair ranking (most ROIs covered with primers unique in the",
            "genome, then most ROIs covered, then smallest total",
            "viewpoint-to-ROI distance, then smallest total Primer3 penalty):")
        else c(
            "Enzyme pair ranking (most ROIs covered, then smallest total",
            "viewpoint-to-ROI distance, then smallest total Primer3 penalty):"))
    out <- c(out, paste0("  ", .formatTable(selection$ranking)), "")
    if (length(parameters)) {
        vals <- vapply(parameters, function(x) paste(x, collapse = "/"),
            character(1))
        out <- c(out, "Run parameters:",
            sprintf("  %s = %s", names(parameters), vals), "")
    }
    out
}

.oligoName <- function(df, suffix) {
    paste(df$ROI_name, df$RE_pair, paste0("fe", sub(".*_fe_", "", df$fe_name)),
        suffix, sep = "_")
}

.primerLines <- function(label, name, full, gsp, tm, len, chrom, from, to,
    strand) {
    c(sprintf("  %-12s %s", label, name),
        sprintf("    ORDER (5'->3', %d nt): %s", nchar(full), full),
        sprintf("    gene-specific part:    %s  (%d nt, Tm %.1f C)", gsp, len,
            tm),
        sprintf("    genomic location: %s:%d-%d (%s strand)", chrom, from, to,
            strand))
}

.gapLine <- function(gap) {
    if (gap == 0) return("  Reading primer 3' end: includes the RE1 site")
    sprintf(paste("  Reading primer 3' end: %d nt before the RE1 site",
        "(read 1 spends %d nt on viewpoint sequence)"), gap, gap)
}

.orderingPrimers <- function(sel, enzymePair, k = 1, more = FALSE) {
    title <- if (k == 1 && !more) "PRIMERS TO ORDER (one pair per viewpoint)"
        else sprintf("PRIMERS TO ORDER, CHOICE %d: enzyme pair %s %s", k,
            enzymePair, "(one pair per viewpoint)")
    out <- c(.rule(), title, .rule())
    for (i in seq_len(nrow(sel))) {
        s <- sel[i, ]
        out <- c(out, "",
            sprintf("[%s] Viewpoint %s  (enzyme pair %s)",
                if (k == 1) i else paste0(k, ".", i), s$ROI_name, s$RE_pair),
            sprintf("  Viewpoint fragment end: %s:%d-%d (%d bp), %d bp from %s",
                s$fe_chr, s$fe_start, s$fe_end, s$frag_width,
                as.integer(s$distance_to_ROI), "ROI"),
            sprintf("  RE1 on the %s end; viewpoint position (vpPos): %d",
                s$RE1_side, s$viewpoint_pos),
            .gapLine(s$READING_PRIMER_gap_to_RE1),
            sprintf("  Primer3 pair: %s (pair penalty %.3f, Tm diff %.1f C)",
                s$primer_name, s$PRIMER_PAIR_PENALTY,
                abs(s$READING_PRIMER_TM - s$NONREADING_PRIMER_TM)),
            .specificityLine(s),
            .primerLines("READING", .oligoName(s, "R"),
                s$READING_PRIMER_SEQUENCE_WITH_OVERHANG,
                s$READING_PRIMER_SEQUENCE, s$READING_PRIMER_TM,
                s$READING_PRIMER_len, s$chrom, s$READING_PRIMER_START_coord,
                s$READING_PRIMER_END_coord, s$READING_PRIMER_strand),
            .primerLines("NON-READING", .oligoName(s, "nR"),
                s$NONREADING_PRIMER_SEQUENCE_WITH_OVERHANG,
                s$NONREADING_PRIMER_SEQUENCE, s$NONREADING_PRIMER_TM,
                s$NONREADING_PRIMER_len, s$chrom,
                s$NONREADING_PRIMER_START_coord,
                s$NONREADING_PRIMER_END_coord, s$NONREADING_PRIMER_strand),
            sprintf("  Expected start of read 1 (primer -> RE1, %d nt):",
                nchar(s$expected_read_start)),
            paste0("    ", s$expected_read_start))
    }
    out
}

.orderingAdditional <- function(a, k) {
    c("", .rule(), sprintf(paste("CHOICE %d: a separate 4C template made with",
        "%s (RE1 %s, RE2 %s)."), k, a$enzymePair, a$firstCutter,
        a$secondCutter),
        "Order these too to have a second template to fall back on.",
        .orderingPrimers(a$selected, a$enzymePair, k),
        if (length(a$uncovered)) c("", paste0("  Not covered by ",
            a$enzymePair, ": ", paste(a$uncovered, collapse = ", "))))
}

.specificityLine <- function(s) {
    if (!"primer_pair_unique" %in% names(s)) return(character(0))
    line <- sprintf(paste("  Genome matches of the primer 3' ends:",
        "reading %d, non-reading %d"), s$READING_PRIMER_genome_hits,
        s$NONREADING_PRIMER_genome_hits)
    if (s$primer_pair_unique) return(paste(line, "(unique)"))
    c(line, paste("  WARNING: not unique in the genome; this pair may prime",
        "off-target products. No unique pair was found for this ROI with",
        "this enzyme pair."))
}

.orderingUncovered <- function(selection) {
    if (length(selection$uncovered) == 0) return(character(0))
    alt <- selection$alternatives
    out <- c("", .rule(), paste("VIEWPOINTS NOT COVERED BY",
        selection$enzymePair), .rule("-"),
        "No primers were found for these ROIs with the chosen enzyme pair.",
        "They need a separate 4C template made with another enzyme pair:")
    for (roi in selection$uncovered) {
        a <- alt[alt$ROI_name == roi, , drop = FALSE]
        out <- c(out, if (nrow(a) == 0) {
            sprintf("  %s: no primers found with any enzyme pair.", roi)
        } else {
            sprintf("  %s: %s", roi, paste(sprintf("%s (%s, %d bp from ROI%s)",
                a$RE_pair, a$primer_name, as.integer(a$distance_to_ROI),
                .uniquenessTag(a)), collapse = "; "))
        })
    }
    out
}

## ", unique" or ", NOT unique: genome matches reading r / non-reading n"
## for each row; empty when uniqueness was not checked.
.uniquenessTag <- function(df) {
    if (!"primer_pair_unique" %in% names(df)) return(rep("", nrow(df)))
    ifelse(df$primer_pair_unique, ", unique in genome",
        sprintf(", NOT unique: genome matches reading %d / non-reading %d",
            df$READING_PRIMER_genome_hits, df$NONREADING_PRIMER_genome_hits))
}

.orderingBackups <- function(bk) {
    if (nrow(bk) == 0) return(character(0))
    out <- c("", .rule(),
        "BACKUP PRIMER PAIRS (same enzymes; order only if the first fails)",
        .rule("-"))
    for (k in seq_len(nrow(bk))) {
        b <- bk[k, ]
        out <- c(out,
            sprintf("  %s backup %d: %s (%d bp from ROI, penalty %.3f%s)",
                b$ROI_name, b$rank_within_ROI - 1, b$primer_name,
                as.integer(b$distance_to_ROI), b$PRIMER_PAIR_PENALTY,
                .uniquenessTag(b)),
            paste0("    READING     ", b$READING_PRIMER_SEQUENCE_WITH_OVERHANG),
            paste0("    NON-READING ",
                b$NONREADING_PRIMER_SEQUENCE_WITH_OVERHANG))
    }
    out
}

.orderSheet <- function(selection) {
    parts <- c(list(selection), selection$additional)
    sheets <- lapply(seq_along(parts), function(k)
        .orderSheetOne(parts[[k]]$selected, parts[[k]]$enzymePair, k))
    .dropRownames(do.call(rbind, sheets))
}

.orderSheetOne <- function(sel, enzymePair, k) {
    one <- function(type, prefix, suffix) {
        data.frame(ROI = sel$ROI_name, oligo_name = .oligoName(sel, suffix),
            primer_type = type,
            sequence_5to3 = toupper(sel[[paste0(prefix,
                "_PRIMER_SEQUENCE_WITH_OVERHANG")]]),
            gene_specific_part = sel[[paste0(prefix, "_PRIMER_SEQUENCE")]],
            Tm_gene_specific = sel[[paste0(prefix, "_PRIMER_TM")]],
            stringsAsFactors = FALSE)
    }
    sheet <- rbind(one("reading", "READING", "R"),
        one("nonreading", "NONREADING", "nR"))
    if ("READING_PRIMER_genome_hits" %in% names(sel))
        sheet$genome_matches_3prime <- c(sel$READING_PRIMER_genome_hits,
            sel$NONREADING_PRIMER_genome_hits)
    sheet <- sheet[order(match(sheet$ROI, sel$ROI_name),
        sheet$primer_type != "reading"), ]
    sheet$length_nt <- nchar(sheet$sequence_5to3)
    sheet$enzyme_pair <- rep(enzymePair, nrow(sheet))
    sheet$choice <- rep(k, nrow(sheet))
    sheet
}
