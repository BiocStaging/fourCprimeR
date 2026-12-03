#!/usr/bin/env bash
# Double-click in Finder to stop the fourCprimeR web app (macOS).
cd "$(dirname "$0")" || exit 1
export PATH="$PATH:/usr/local/bin:/opt/homebrew/bin:$HOME/.docker/bin:/Applications/Docker.app/Contents/Resources/bin"
bash ./run_fourcprimer.sh --stop
echo
read -r -n 1 -s -p "Press any key to close this window." || true
echo
