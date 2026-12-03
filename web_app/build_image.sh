#!/usr/bin/env bash
# Build the fourCprimeR web-app image from this repository, where the
# package is at the repository root and the app is in web_app/.
#
#   web_app/build_image.sh                      # slim image: fourcprimer-web
#   web_app/build_image.sh --build-arg GENOMES=all -t fourcprimer-web:genomes
#
# Extra arguments go to `docker build`. The Dockerfile expects a build
# context holding fourCprimeR/ (the package) and web_app/ next to each
# other, as in the GitHub workflow; this script assembles one in a
# temporary folder.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
ctx=$(mktemp -d)
trap 'rm -rf "$ctx"' EXIT
mkdir -p "$ctx/fourCprimeR" "$ctx/web_app"
# Package: the repository root without the app, the workflow and git data.
tar -C "$repo" --exclude ./web_app --exclude ./.github --exclude ./.git \
    --exclude '*.Rcheck' --exclude .DS_Store -cf - . | tar -C "$ctx/fourCprimeR" -xf -
tar -C "$repo/web_app" --exclude .DS_Store -cf - . | tar -C "$ctx/web_app" -xf -
tags=()
case " $* " in *" -t "*|*" --tag "*) ;; *) tags=(-t fourcprimer-web) ;; esac
docker build -f "$ctx/web_app/Dockerfile" ${tags[@]+"${tags[@]}"} "$@" "$ctx"
