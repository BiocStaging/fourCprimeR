# fourCprimeR web app

A Shiny front end for the [fourCprimeR](..) R package (the repository root): paste or
upload regions of interest (viewpoints), choose a genome build, and get
4C-seq reading/non-reading primers with Illumina tails, the enzyme-pair
ranking, and ready-to-order oligo files (main enzyme pair plus second
choice), without installing R.

## Quick start: run the app on your computer

Everything the app needs (R, Primer3, fourCprimeR) is inside a Docker
image, and the app downloads the genome builds you choose. You install only
Docker. This works on Windows 10/11, macOS (Intel or Apple Silicon) and
Linux.

**1. Install Docker Desktop.** Download it from
<https://www.docker.com/products/docker-desktop/>, install it and start it.
Wait until Docker Desktop says it is running.
* Windows: choose the **WSL 2** backend when asked (the default). The PC
  needs virtualization turned on in the BIOS, as most PCs have it.
* Give Docker at least 4 GB of memory (Docker Desktop → Settings →
  Resources) if you will use the uniqueness check on human or mouse.
* Disk: about 2.5 GB for the app, plus 0.02–0.8 GB per genome build.

**2. Download this repository.** On the repository's GitHub page click
the green **Code** button → **Download ZIP**, and unzip it anywhere (or
`git clone` it). The app's files are in the `web_app` folder. Keep them
together: each double-click file runs the script next to it.

**3. Start the app.** In the `web_app` folder, double-click:
* **Windows:** `run_fourcprimer.cmd`. If Windows SmartScreen warns about
  a downloaded file, click *More info* → *Run anyway*.
* **macOS:** `run_fourcprimer.command`. The first time, macOS may refuse a
  downloaded script: right-click it → *Open* → *Open*. If it says the file
  is not executable, open Terminal and run `chmod +x` on
  `run_fourcprimer.command`, `run_fourcprimer.sh` and
  `stop_fourcprimer.command` (drag them onto the Terminal window to type
  their paths).
* **Linux:** run `./run_fourcprimer.sh` in a terminal.

A window shows the progress. The first start downloads the app image
(about 520 MB); later starts download only what changed. When the app is
ready, it opens in your browser at <http://localhost:7860>. If the window
reports that the image cannot be downloaded, see step 6.

**4. Use the app.** Choose a genome build. The first time you use a build,
click its **Download** button (once per build: genomes are kept in the
Docker volume `fourcprimer-genomes` and survive restarts and updates).
Then paste your regions of interest, or click **Load example ROIs**, and
click **Design primers**.

**5. Stop the app.** Double-click `stop_fourcprimer.cmd` (Windows) or
`stop_fourcprimer.command` (macOS), run `./run_fourcprimer.sh --stop`
(Linux), or stop the container `fourcprimer` in Docker Desktop. To start
again, repeat step 3.

**6. If the image cannot be downloaded, build it yourself.** The published
image is `ghcr.io/drierlab/fourcprimer-web`. If the start window says it
"could not get" it (for example "denied", while the repository is not
public), build the image on your computer from the downloaded repository:
* **Windows:** double-click `build_image.cmd` in the `web_app` folder.
* **macOS / Linux:** in a terminal, in the unzipped repository folder,
  run `bash web_app/build_image.sh`.

The build downloads R and Bioconductor packages and needs an internet
connection. It makes an image named `fourcprimer-web`. Then go back to
step 3: when the published image cannot be downloaded, the start scripts
use `fourcprimer-web` instead.

**Updating.** The start scripts download a newer published image by
themselves. If you built the image yourself, download the repository again
(or `git pull`) and repeat step 6. Your downloaded genomes are kept either
way.

**Removing.** Stop the app, then remove the genomes with
`docker volume rm fourcprimer-genomes` and the image in Docker Desktop
(Images), or uninstall Docker Desktop.

### Start-script options

From a terminal, the start scripts and launchers take options:
`-p 8080` / `-Port 8080` for another port, `--no-pull` /
`-NoPull` to skip the update check, and `--image NAME` / `-Image NAME` to
run another image. If the published image cannot be pulled and is not on
the computer, the scripts use a locally built image named
`fourcprimer-web` (the name `build_image` gives it), so a
double-click also works for a local build. Without the scripts:

```bash
docker run -d --name fourcprimer -p 7860:7860 -v fourcprimer-genomes:/genomes ghcr.io/drierlab/fourcprimer-web:latest
```

See the downloaded genomes with `docker volume inspect fourcprimer-genomes`
and remove them all with `docker volume rm fourcprimer-genomes` (after
stopping the app).

## Files

```
web_app/
├── app.R           UI and server
├── R/genomes.R     reads genomes.yaml, genome status and downloads
├── R/rois_input.R  parses pasted/uploaded ROIs (ROI format or BED)
├── R/worker.R      the design job, run in a background R process (callr)
├── genomes.yaml    the genome builds offered and their example ROIs
├── Dockerfile      container for Hugging Face Spaces / ShinyProxy / Docker
├── run_fourcprimer.sh   start the container (macOS, Linux)
├── run_fourcprimer.ps1  start the container (Windows PowerShell)
├── run_fourcprimer.cmd, stop_fourcprimer.cmd          double-click (Windows)
├── run_fourcprimer.command, stop_fourcprimer.command  double-click (macOS)
├── build_image.sh  build the image locally from this repository (macOS, Linux)
├── build_image.ps1, build_image.cmd  the same for Windows (.cmd: double-click)
├── tests/smoke_test.R              checks an installed app or image
└── README.md
```

The GitHub Actions workflow that builds and publishes the image is
`.github/workflows/docker-image.yml` at the repository root.

## What the app does

* **Input**: one ROI per line, either the fourCprimeR format
  `name<TAB>chr:start-end[<TAB>distance]` (`chr:position` and commas are
  allowed) or BED (`chr<TAB>start<TAB>end[<TAB>name]`, 0-based start;
  unnamed lines are named `chr:start-end`), one format for all lines. The
  text is read by `fourCprimeR::readROIs()` and checked by `prepareROIs()`;
  the app only turns spaces into tabs on lines without a tab (pasting often
  loses tabs, so ROI names with spaces need real tabs) and fills in the
  optional distance column where only some lines give it. Uploaded `.txt`,
  `.tsv` and `.bed` files are loaded into the text box. At most
  `FOURCPRIMER_MAX_ROIS` (default 50) ROIs per run.
* **Options** (as in `design4CPrimers()` / `writeResults()`): enzyme pairs
  (the six `defaultEnzymePairs()`, plus custom pairs as
  `name firstCutter secondCutter`), number of enzyme pairs to order
  (`nEnzymePairs`, default 2), main enzyme pair (automatic or fixed),
  backup pairs per ROI, `readingPrimerAtRE1` (prefer / force / free),
  distance to ROI, minimum fragment-end width, primer-to-RE distances, Tm
  range and maximum Tm difference, uniqueness check (off by default), unique-only, redesign
  of non-unique fragment ends, and the 3'-end length checked.
* **Run**: in a separate R process (`callr::r_bg`) so the app stays
  responsive; the log is streamed as progress. A run can be cancelled, and
  is stopped after `FOURCPRIMER_MAX_SECONDS` (default 3600). At most
  `FOURCPRIMER_MAX_JOBS` (default 2) runs at a time per app process.
* **Output**: enzyme-pair summary and ranking, the order sheet, the ordering
  notes, and downloads: all files as a zip, the ordering `.txt` and `.tsv`,
  primer and fragment-end BED files, and the full result as `.rds`.
* **Errors** are shown in the app for: Primer3 missing (also a banner at
  start-up), malformed ROI lines, duplicate ROI
  names, ROI chromosome names not in the chosen build (with the build's
  sequence names and a `chr1` vs `1` hint), ROIs beyond the chromosome end,
  and invalid settings.

## Genome builds

`genomes.yaml` maps a short id and label to a BSgenome package (and its
installed size). What the app offers depends on `FOURCPRIMER_GENOME_LIB`:

* **Set to a writable folder** (the Docker image: `/genomes`): every entry
  is listed; a build whose package is missing is marked "not downloaded
  (size)", and selecting it shows a **Download** button that installs the
  BSgenome package from Bioconductor into that folder, in the background
  with progress. One download runs at a time per server; the free disk
  space is checked first, and failures (no internet, disk full) are shown
  under the button. Runs on a build that is not downloaded are refused
  with a message.
* **Not set** (e.g. running the app from R): only builds whose package is
  installed in R are listed.

To add a build, add an entry (and rebuild the image).

| id | BSgenome package | installed size | sequences searched for uniqueness | sequences skipped (name has `_`) |
|---|---|---|---|---|
| hg38 | BSgenome.Hsapiens.UCSC.hg38 | 787 MB | 25: chr1–22, X, Y, M (3,088 Mb) | 686 alt/fix, random, chrUn (211 Mb) |
| hs1 (T2T-CHM13 v2.0) | BSgenome.Hsapiens.UCSC.hs1 | 744 MB | 25: chr1–22, X, Y, M (3,117 Mb) | none |
| mm39 | BSgenome.Mmusculus.UCSC.mm39 | 666 MB | 22: chr1–19, X, Y, M (2,723 Mb) | 39 random, chrUn (5 Mb) |
| rn7 | BSgenome.Rnorvegicus.UCSC.rn7 | 645 MB | 23: chr1–20, X, Y, M (2,634 Mb) | 153 random, chrUn (14 Mb) |
| danRer11 | BSgenome.Drerio.UCSC.danRer11 | 401 MB | 26: chr1–25, M (1,345 Mb) | 1,897 alt and chrUn (334 Mb, of which 28 Mb chrUn) |
| dm6 | BSgenome.Dmelanogaster.UCSC.dm6 | 34 MB | 8: chr2L, 2R, 3L, 3R, 4, X, Y, M (138 Mb) | 1,862 random, chrUn (6 Mb) |
| ce11 | BSgenome.Celegans.UCSC.ce11 | 24 MB | 7: chrI–V, X, M (100 Mb) | none |

All seven were tested with the app's worker on real ROIs (two per build,
plus three for hg38): each produced primers for every ROI, a chosen and a
second-choice enzyme pair, and the ordering, BED, RDS and zip files.

All use UCSC sequence names (`chr1`, `chrX`, `chr2L`, `chrI`, ...), so ROIs
must use them too. As in fourCprimeR, the genome-wide uniqueness check (when turned on)
searches every sequence whose name has no `_` (the primary chromosomes and
chrM), not the `_random`, `chrUn_`, `_alt` or `_fix` sequences.


## Run locally

Needs R ≥ 4.6, Primer3 (`primer3_core` on the `PATH`, or `PRIMER3_CORE`
set), the installed fourCprimeR package, the CRAN packages shiny, bslib,
callr and yaml, and the BSgenome packages you want to offer.

From the repository root:

```bash
Rscript -e 'shiny::runApp("web_app", port = 7860)'
```

then open <http://localhost:7860>. The app reads `genomes.yaml` from the
app folder; set `FOURCPRIMER_GENOMES=/path/to/genomes.yaml` to use another.
To enable in-app genome downloads, also set `FOURCPRIMER_GENOME_LIB` to a
folder for them (it is put first on the R library path; BiocManager must
be installed).

Several app processes may share the genome folder (e.g. one ShinyProxy
container per user on one volume). While a build is installed, the
installing process holds `<folder>/.install-<package>.lock` and touches it
every 10 s; other processes show "being downloaded by another user" and
pick the genome up when it is done. If the installing process dies (its
container is removed when the user leaves), the lock goes stale after 60 s
and the next download takes it over, removing R's leftover
`00LOCK-<package>` folder.

## Docker

The Dockerfile needs a build context with the package in `fourCprimeR/`
and the app in `web_app/`. `build_image.sh` assembles one from this
repository (package at the root) and builds the image `fourcprimer-web`:

```bash
web_app/build_image.sh
```

```bash
docker run --rm -p 7860:7860 -v fourcprimer-genomes:/genomes fourcprimer-web
```

The image is based on the pinned `rocker/r-ver:4.6.2` (by digest; R 4.6.2
on Ubuntu 26.04, amd64 and arm64). It installs Primer3, zip and the system
libraries from apt (Primer3 2.6.1), shiny/bslib/callr/yaml and
fourCprimeR's Bioconductor dependencies (Bioconductor 3.24), and fourCprimeR from the package source. It
runs as uid 1000 and listens on port 7860.

**Genomes.** By default the image contains no genome (**slim image:
520 MB download, 2.0 GB on disk**, measured on linux/arm64; the old
image with all genomes on the Bioconductor base was 4.9 GB / 9–14 GB). Users download the builds they need in the app; they go to
`/genomes`, which should be a named volume (`-v fourcprimer-genomes:/genomes`,
as above and in the run scripts) so they are kept across restarts and image
updates. Without `-v`, Docker creates an anonymous volume that is lost with
`docker run --rm`. To build genomes into the image instead (hosts without
persistent disk, offline use):

```bash
web_app/build_image.sh --build-arg GENOMES=all -t fourcprimer-web:genomes
web_app/build_image.sh --build-arg GENOMES="hg38 mm39" -t fourcprimer-web:hg38-mm39
```

Built-in genomes are in the image's R library and are always listed;
`/genomes` still takes downloads of the others. The seven builds together
are 3.3 GB installed (sizes in the table above).

Environment variables: `FOURCPRIMER_MAX_JOBS` (concurrent runs, default 2),
`FOURCPRIMER_MAX_ROIS` (default 50), `FOURCPRIMER_MAX_SECONDS` (default
3600), `FOURCPRIMER_GENOME_LIB` (download folder, `/genomes` in the image;
set it to an empty value to turn downloads off), `PRIMER3_CORE`,
`FOURCPRIMER_GENOMES`.

### RAM

Each run is its own R process. The uniqueness check loads one chromosome
at a time and matches all primer 3' ends against it. Plan for **2–4 GB** of
RAM per run on a mammalian genome: a 3-ROI hg38 run with the uniqueness
check peaked at 3.2 GB for the whole container (Docker on Apple Silicon);
without the check, runs need far less. Allow about 1 GB for
the app plus 2–4 GB per concurrent run: with the default
`FOURCPRIMER_MAX_JOBS=2`, give the container 8 GB or more.

## Publishing the image with GitHub Actions

`.github/workflows/docker-image.yml` (at the repository root) builds the image for linux/amd64 and
linux/arm64 on native GitHub runners, tests each one, and publishes a
single multi-arch image to the GitHub container registry as
`ghcr.io/<owner>/fourcprimer-web`.

Setup, once:

The workflow is set up for this repository's layout (`PKG_DIR: .`, the
package at the root; `web_app` and `.github` are in `.Rbuildignore`).

1. Push a version tag, e.g. `git tag v1.0.0 && git push origin v1.0.0`.
   The workflow publishes tags `1.0.0`, `1.0` and `latest`. Pushes to
   `devel` (or `main`) that touch the package or app publish tag `devel`
   (or `main`); pull requests
   build and test without publishing.
2. Optional: run the workflow by hand (Actions → Docker image → Run
   workflow) with **genomes** set to `all` (or ids such as `hg38 mm39`) to
   publish an image with genomes built in; its tags end in `-genomes`
   (e.g. `latest-genomes`, `devel-genomes`). The default image is slim.
3. After the first run, open the package page (repository → Packages →
   fourcprimer-web → Package settings) and set the visibility to
   **Public**, so users can pull without logging in.

What each run checks, on both architectures, before anything is tagged:
the container answers on port 7860, and `tests/smoke_test.R` passes
(Primer3 ≥ 2.5 runs; in the slim image ce11 is downloaded into
`/genomes` as the app's Download button does it; every installed genome
package loads and contains its example ROIs' chromosomes; the ce11
examples get unique primer pairs with the uniqueness check; and, if hg38
is installed, an hg38 example designs without it). You can run the same test outside Docker with
`Rscript web_app/tests/smoke_test.R web_app`.

The arm64 job uses GitHub's free ARM runners for public repositories; for
a private repository use a paid ARM runner or QEMU emulation (slow). Each
build needs most of a runner's disk, so the workflow frees space first;
the per-architecture layer cache is kept in the registry as
`buildcache-slim-linux-amd64`, `buildcache-slim-linux-arm64` (and
`buildcache-genomes-…`) tags.

## Hugging Face Space

1. Create a new Space at <https://huggingface.co/new-space>, SDK **Docker**,
   blank template. The free CPU tier (2 vCPU, 16 GB RAM, 50 GB disk) is
   enough; keep `FOURCPRIMER_MAX_JOBS=2`.

   A free Space has no persistent disk: anything downloaded in the app is
   lost when the Space restarts or sleeps. So build the genomes into the
   Space's image: in the Space's copy of the Dockerfile, change
   `ARG GENOMES=none` to `ARG GENOMES=all` (or a list of ids), and set
   `ENV FOURCPRIMER_GENOME_LIB=` there too if visitors should not download
   other builds. (With paid persistent storage, mount it at `/genomes`
   instead.)
2. Clone the Space repository and copy into it, keeping this layout (the
   Dockerfile expects `fourCprimeR/` and `web_app/` next to each other):

   ```
   <space repo>/
   ├── Dockerfile          (copy of web_app/Dockerfile)
   ├── README.md           (Space card, see below)
   ├── fourCprimeR/        (the package: this repository without web_app/ and .github/)
   └── web_app/            (app.R, R/, genomes.yaml)
   ```

3. Put this YAML header at the top of the Space's `README.md`:

   ```yaml
   ---
   title: fourCprimeR
   emoji: 🧬
   colorFrom: blue
   colorTo: green
   sdk: docker
   app_port: 7860
   pinned: false
   license: artistic-2.0
   short_description: Design 4C-seq primers and choose restriction enzymes
   ---
   ```

4. `git add`, commit and push. The Space builds the image (with
   `GENOMES=all`, much of the build is installing the BSgenome packages)
   and starts the app. Free
   Spaces sleep after 48 h without visitors and restart on the next visit.

Large files: nothing large is committed; the genome packages are
downloaded from Bioconductor during the build.

## ShinyProxy / Shiny Server

* **ShinyProxy**: use the same image; in `application.yml` set
  `container-image: fourcprimer-web` and `port: 7860` (ShinyProxy maps it),
  `container-memory-limit: 8g`, and mount one shared volume for all users'
  containers at `/genomes` (`container-volumes: ["fourcprimer-genomes:/genomes"]`)
  or use an image built with `GENOMES=all`. Downloads into the shared volume
  are safe across containers (see the lock described under "Run
  locally"); mount it read-only (`fourcprimer-genomes:/genomes:ro`) to offer
  only the genomes already in it, without Download buttons. As every user
  gets a container, `FOURCPRIMER_MAX_JOBS=1` (`container-env`) is enough.
  On Kubernetes the shared volume needs a ReadWriteMany claim, and the pod
  `fsGroup: 1000` (via `kubernetes-pod-patches`) so uid 1000 can write it.
* **Shiny Server**: install the R packages, Primer3 and BSgenome packages
  on the server and copy `web_app/` into the site directory (e.g.
  `/srv/shiny-server/fourcprimer/`). Set the `FOURCPRIMER_*` variables in
  the server's environment if needed.
