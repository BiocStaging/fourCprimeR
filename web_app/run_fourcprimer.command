#!/usr/bin/env bash
# Double-click in Finder to start the fourCprimeR web app in Docker (macOS).
# Runs run_fourcprimer.sh from this folder; the window stays open so you can
# read the messages.
cd "$(dirname "$0")" || exit 1
# Docker Desktop's command-line tools, in case they are not on the PATH.
export PATH="$PATH:/usr/local/bin:/opt/homebrew/bin:$HOME/.docker/bin:/Applications/Docker.app/Contents/Resources/bin"
bash ./run_fourcprimer.sh "$@"
echo
read -r -n 1 -s -p "Press any key to close this window." || true
echo
