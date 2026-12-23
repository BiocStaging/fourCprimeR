# fourCprimeR

Design reading and non-reading inverse-PCR primers for 4C-seq, and choose a
pair of restriction enzymes that works for several viewpoints at once, so they
can all be profiled from a single 4C template.

## Installation

The development version from GitHub:

```r
BiocManager::install("drierlab/fourCprimeR")
```

Primer3 (>= 2.5.0) must be installed so that `primer3_core` is on the `PATH`
(e.g. `apt install primer3`, `brew install primer3`, or the Windows binaries
from the [Primer3 releases](https://github.com/primer3-org/primer3/releases)).
See [`INSTALL`](INSTALL) for step-by-step instructions for Linux, macOS and
Windows.

## Usage

```r
library(fourCprimeR)
res <- design4CPrimers("rois.txt", "hg38")
writeResults(res, "my4C")   # RDS, BED files and primer ordering files
```

`my4C_primers_to_order.txt` explains exactly which oligos to order;
`my4C_primers_to_order.tsv` is an order sheet. See
`vignette("fourCprimeR")` for details.

A command-line script, `inst/scripts/run_fourCprimeR.R`, takes the same
settings as options (`Rscript run_fourCprimeR.R --help`).

## Web app

A Shiny web app runs the same design in a browser, without installing R.
It runs in Docker on Windows, macOS and Linux (Intel/AMD and ARM), from
the image `ghcr.io/drierlab/fourcprimer-web`. Its source, start scripts
and instructions are on the
[`web-app` branch](https://github.com/DrierLab/fourCprimeR/tree/web-app)
of this repository:

1. Install and start [Docker Desktop](https://www.docker.com/products/docker-desktop/).
2. Open the [`web-app` branch](https://github.com/DrierLab/fourCprimeR/tree/web-app),
   click **Code** → **Download ZIP** there, and unzip it.
3. In the `web_app` folder, double-click `run_fourcprimer.cmd` (Windows)
   or `run_fourcprimer.command` (macOS), or run `./run_fourcprimer.sh`
   (Linux). The app opens in your browser at <http://localhost:7860>.
4. Choose a genome build and click its **Download** button the first
   time; genomes are kept between runs.

Step-by-step instructions, building the image yourself, stopping and
updating the app, and server deployment (Hugging Face, ShinyProxy) are in
[`web_app/README.md`](https://github.com/DrierLab/fourCprimeR/blob/web-app/web_app/README.md)
on that branch.

## Repository layout

The `devel` branch (the default) holds only the R package, as Bioconductor
requires. The `web-app` branch holds the package plus the web app
(`web_app/`) and the workflow that builds and tests its Docker image
(`.github/workflows/`).

## Citation

If you use fourCprimeR, please cite:

Haj-Yahia A, Abu Goush T, Hecht M, Drier Y (2026). fourCprimeR automates
4C-seq primer and restriction enzyme pair design for efficient
multi-viewpoint experiments. *bioRxiv*.
<https://doi.org/10.64898/2026.12.11.773467>

`citation("fourCprimeR")` gives the reference in BibTeX as well.

fourCprimeR designs primers with Primer3, so please cite Primer3 too:

- Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M,
  Rozen SG (2012). Primer3 - new capabilities and interfaces. *Nucleic Acids
  Research* 40(15):e115. <https://doi.org/10.1093/nar/gks596>
- Koressaar T, Remm M (2007). Enhancements and modifications of primer design
  program Primer3. *Bioinformatics* 23(10):1289-1291.
  <https://doi.org/10.1093/bioinformatics/btm091>

The default Primer3 settings (`inst/extdata/primer3_settings.txt`) are
derived from `settings_files/p3_th_settings.txt` in the
[Primer3 source](https://github.com/primer3-org/primer3), which is
distributed under the GPL-2.0 license.

## Authors

- Ameen Haj-Yahia ([GitHub](https://github.com/ameenhy),
  [ORCID 0009-0008-6715-6997](https://orcid.org/0009-0008-6715-6997))
- Yotam Drier, maintainer
  ([ORCID 0000-0003-1725-2995](https://orcid.org/0000-0003-1725-2995))
