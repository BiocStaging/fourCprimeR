## Read pasted or uploaded regions of interest ------------------------------
##
## The parsing itself is fourCprimeR's: the text is written to a temporary
## file and read with fourCprimeR::readROIs(), which accepts the fourCprimeR
## ROI format (name <TAB> chr:start-end [<TAB> distance]) and BED
## (chr <TAB> start <TAB> end [<TAB> name ...], 0-based start), and skips
## blank, "#", "track" and "browser" lines; fourCprimeR::prepareROIs() then
## checks the coordinates. The app only adds what a web form needs:
##   * lines without a tab (tabs are often lost when pasting into a text
##     box) have their runs of spaces turned into tabs;
##   * a cap on the number of ROIs per run;
##   * error messages that say which input could not be read.
## Chromosome names are checked against the chosen genome in the worker.
## Returns the data.frame from readROIs().

parseROIText <- function(text, maxROIs = Inf) {
    lines <- sub("\\s+$", "", unlist(strsplit(text %||% "", "\r?\n")))
    roi <- nzchar(trimws(lines)) &
        !grepl("^\\s*(#|track\\b|browser\\b)", lines)
    if (!any(roi))
        stop("No regions of interest given. Paste one ROI per line, e.g.\n",
            "EPOR_promoter<TAB>chr19:11,377,000-11,377,300\n",
            "or a BED line: chr19<TAB>11376999<TAB>11377300<TAB>EPOR_promoter",
            call. = FALSE)
    if (sum(roi) > maxROIs)
        stop(sum(roi), " ROIs given; this server accepts at most ", maxROIs,
            " per run.", call. = FALSE)
    noTab <- roi & !grepl("\t", lines)
    lines[noTab] <- gsub("[ ]+", "\t", trimws(lines[noTab]))
    ## Only some lines give the optional distance column: give the others an
    ## empty one, since readROIs() needs the same number of columns per line.
    nf <- lengths(strsplit(lines, "\t", fixed = TRUE))
    if (any(nf[roi] == 3) && all(nf[roi] %in% c(2, 3)))
        lines[roi & nf == 2] <- paste0(lines[roi & nf == 2], "\tNA")
    tmp <- tempfile(fileext = ".txt")
    on.exit(unlink(tmp))
    writeLines(lines, tmp)
    tab <- tryCatch(suppressWarnings(fourCprimeR::readROIs(tmp)),
        error = function(e) stop("Could not read the ROIs: ",
            conditionMessage(e), ". Use one format for all lines: ",
            "'name<TAB>chr:start-end[<TAB>distance]' or BED ",
            "'chr<TAB>start<TAB>end[<TAB>name]'.", call. = FALSE))
    tryCatch(fourCprimeR::prepareROIs(tab),
        error = function(e) stop("Could not read the ROIs: ",
            conditionMessage(e), call. = FALSE))
    tab
}

## Custom enzyme pairs, one per line: [name] firstCutter secondCutter (sites or names)
parseEnzymeText <- function(text) {
    lines <- trimws(unlist(strsplit(text %||% "", "\r?\n")))
    lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
    if (!length(lines)) return(NULL)
    f <- strsplit(lines, "[[:space:],;]+")
    if (any(!lengths(f) %in% 2:3))
        stop("Custom enzyme pairs: write one pair per line as ",
            "'firstCutter secondCutter' or 'name firstCutter secondCutter', ",
            "with sites or enzyme names, e.g. 'HindIII DpnII' or ",
            "'DpnII_BfaI GATC CTAG'")
    f <- lapply(f, function(x) if (length(x) == 2)
        c(paste(x, collapse = "_"), x) else x)
    fourCprimeR::makeEnzymePairs(vapply(f, `[`, "", 1),
        vapply(f, `[`, "", 2), vapply(f, `[`, "", 3))
}
