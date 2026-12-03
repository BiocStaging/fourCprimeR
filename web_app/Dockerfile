# fourCprimeR web app
#
# Build from the PROJECT ROOT (the folder that holds both fourCprimeR/ and
# web_app/), so the package source can be copied in:
#
#   docker build -f web_app/Dockerfile -t fourcprimer-web .
#   docker run --rm -p 7860:7860 -v fourcprimer-genomes:/genomes fourcprimer-web
#
# (or use web_app/run_fourcprimer.sh / run_fourcprimer.ps1, which do the
# second step for you).
#
# Genomes: by default the image contains NO genome package. The app lists
# every build in genomes.yaml and downloads a build's BSgenome package from
# Bioconductor the first time a user asks for it, into /genomes. Mount a
# named volume at /genomes so downloads are kept between runs.
#
# To build genomes into the image instead (for hosts without persistent
# disk, such as a free Hugging Face Space, or for offline use), pass
#   --build-arg GENOMES=all            (every build in genomes.yaml), or
#   --build-arg GENOMES="hg38 mm39"    (only these ids).

# Pinned slim R image: R 4.6.2 on Ubuntu 26.04, linux/amd64 and linux/arm64
# (tag published 2026-11-25; multi-arch index digest).
FROM rocker/r-ver:4.6.2@sha256:b344cf44c8cfb787d9e091cb88a9694fbc771e7600edaa7b545030babfc05bf3

# Bioconductor release that matches R 4.6.
ENV R_BIOC_VERSION=3.24

# System libraries for the R/Bioconductor packages (curl, openssl, XML,
# Rsamtools/Rhtslib; libuv for the prebuilt fs binary used by bslib),
# Primer3 (2.6.1 from Ubuntu) and zip.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        libcurl4-openssl-dev libssl-dev libxml2-dev zlib1g-dev libbz2-dev \
        liblzma-dev libdeflate-dev libuv1 primer3 zip \
    && rm -rf /var/lib/apt/lists/* \
    && primer3_core --about

# R packages: the app's CRAN packages and fourCprimeR's Bioconductor
# dependencies (the CRAN ones come as binaries from the image's repository
# where available; Bioconductor ones are compiled).
RUN Rscript -e ' \
    options(BiocManager.check_repositories = FALSE, Ncpus = parallel::detectCores()); \
    install.packages("BiocManager"); \
    BiocManager::install(c("shiny", "bslib", "callr", "yaml", "BiocGenerics", \
        "Biostrings", "BSgenome", "GenomicRanges", "IRanges", "S4Vectors", \
        "Seqinfo"), update = FALSE, ask = FALSE); \
    pk <- c("shiny", "bslib", "callr", "yaml", "BSgenome", "Biostrings", "GenomicRanges"); \
    ok <- vapply(pk, requireNamespace, TRUE, quietly = TRUE); \
    if (!all(ok)) stop("failed to install: ", paste(pk[!ok], collapse = ", "))' \
    && rm -rf /tmp/Rtmp* /tmp/downloaded_packages

# Optional built-in genomes (see GENOMES above), into the site library.
ARG GENOMES=none
COPY web_app/genomes.yaml /srv/fourcprimer/genomes.yaml
RUN Rscript -e ' \
    sel <- strsplit(trimws(Sys.getenv("GENOMES")), "[ ,]+")[[1]]; \
    if (!length(sel) || identical(sel, "none")) quit(save = "no"); \
    cfg <- yaml::read_yaml("/srv/fourcprimer/genomes.yaml"); \
    ids <- vapply(cfg$genomes, `[[`, "", "id"); \
    pkgs <- vapply(cfg$genomes, `[[`, "", "package"); \
    if (!identical(sel, "all")) { \
        bad <- setdiff(sel, ids); \
        if (length(bad)) stop("unknown genome ids: ", paste(bad, collapse = ", ")); \
        pkgs <- pkgs[ids %in% sel] }; \
    message("Installing: ", paste(pkgs, collapse = ", ")); \
    options(BiocManager.check_repositories = FALSE, timeout = 3600); \
    BiocManager::install(pkgs, update = FALSE, ask = FALSE); \
    ok <- vapply(pkgs, requireNamespace, TRUE, quietly = TRUE); \
    if (!all(ok)) stop("failed to install: ", paste(pkgs[!ok], collapse = ", "))' \
    && rm -rf /tmp/Rtmp* /tmp/downloaded_packages

# fourCprimeR from the local source tree.
COPY fourCprimeR /tmp/fourCprimeR
RUN R CMD INSTALL --no-docs --no-multiarch /tmp/fourCprimeR \
    && rm -rf /tmp/fourCprimeR \
    && Rscript -e 'library(fourCprimeR); stopifnot(nzchar(findPrimer3())); \
        pk <- rownames(installed.packages(.libPaths()[1])); \
        bad <- pk[!vapply(pk, function(p) !inherits(try(loadNamespace(p), \
            silent = TRUE), "try-error"), TRUE)]; \
        if (length(bad)) stop("cannot load: ", paste(bad, collapse = ", "))'

# The app.
COPY web_app/app.R /srv/fourcprimer/app.R
COPY web_app/R /srv/fourcprimer/R

# Run as uid 1000 (Hugging Face Spaces require it). Ubuntu images
# already have a uid-1000 user ("ubuntu"); create one only if missing.
# /genomes is the writable library for downloaded genomes.
RUN (id -u 1000 >/dev/null 2>&1 || useradd -m -u 1000 user) \
    && mkdir -p /home/user /genomes \
    && chown 1000:1000 /home/user /genomes
USER 1000
ENV HOME=/home/user \
    TMPDIR=/tmp \
    R_LIBS=/genomes \
    FOURCPRIMER_GENOME_LIB=/genomes \
    FOURCPRIMER_GENOMES=/srv/fourcprimer/genomes.yaml \
    FOURCPRIMER_MAX_JOBS=2 \
    FOURCPRIMER_MAX_ROIS=50
VOLUME /genomes
WORKDIR /srv/fourcprimer

EXPOSE 7860
CMD ["Rscript", "-e", "shiny::runApp('/srv/fourcprimer', host = '0.0.0.0', port = 7860, launch.browser = FALSE)"]
