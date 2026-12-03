#!/usr/bin/env bash
# Start the fourCprimeR web app in Docker (macOS and Linux).
#
#   ./run_fourcprimer.sh            start (or restart) on http://localhost:7860
#   ./run_fourcprimer.sh -p 8080    use another port
#   ./run_fourcprimer.sh --stop     stop the app
#   ./run_fourcprimer.sh --no-pull  do not check for a newer image
#   ./run_fourcprimer.sh --image fourcprimer-web   run a locally built image
#
# Genomes you download in the app are kept in the Docker volume
# "fourcprimer-genomes", so they survive restarts and image updates.
# Remove them with:  docker volume rm fourcprimer-genomes
#
# Environment variables:
#   FOURCPRIMER_IMAGE   image to run if --image is not given (default
#                       ghcr.io/drierlab/fourcprimer-web:latest)
#   FOURCPRIMER_VOLUME  volume name for genomes (default fourcprimer-genomes)

set -euo pipefail

PUBLISHED="ghcr.io/drierlab/fourcprimer-web:latest"
LOCAL_BUILD="fourcprimer-web"   # the name used in the README's build command
IMAGE="${FOURCPRIMER_IMAGE:-$PUBLISHED}"
VOLUME="${FOURCPRIMER_VOLUME:-fourcprimer-genomes}"
NAME="fourcprimer"
PORT=7860
PULL=1

while [ $# -gt 0 ]; do
    case "$1" in
        -p|--port) PORT="${2:?--port needs a number}"; shift 2 ;;
        --stop)
            if docker container inspect "$NAME" >/dev/null 2>&1; then
                docker rm -f "$NAME" >/dev/null && echo "Stopped."
            else
                echo "The app was not running."
            fi
            exit 0 ;;
        --no-pull) PULL=0; shift ;;
        --image) IMAGE="${2:?--image needs a name}"; shift 2 ;;
        -h|--help) sed -n '2,18p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "Unknown option: $1 (try --help)" >&2; exit 2 ;;
    esac
done

if ! command -v docker >/dev/null 2>&1; then
    echo "Docker is not installed. Install Docker Desktop from" >&2
    echo "https://www.docker.com/products/docker-desktop/ and run this again." >&2
    exit 1
fi
if ! docker info >/dev/null 2>&1; then
    echo "Docker is installed but not running. Start Docker Desktop, wait" >&2
    echo "until it says it is running, and run this again." >&2
    exit 1
fi

# A name without a registry/owner part (e.g. fourcprimer-web) is a local build.
case "$IMAGE" in */*) ;; *) PULL=0 ;; esac

if [ "$PULL" = 1 ]; then
    echo "Checking for the latest image ($IMAGE) ..."
    if ! docker pull "$IMAGE"; then
        if docker image inspect "$IMAGE" >/dev/null 2>&1; then
            echo "Could not pull; using the local copy of $IMAGE."
        elif [ "$IMAGE" = "$PUBLISHED" ] && docker image inspect "$LOCAL_BUILD" >/dev/null 2>&1; then
            echo "Using your locally built image $LOCAL_BUILD instead."
            IMAGE="$LOCAL_BUILD"
        else
            echo >&2
            echo "Could not get $IMAGE." >&2
            echo "Check your internet connection. If you built the image yourself," >&2
            echo "name it with --image, e.g.:  $0 --image fourcprimer-web" >&2
            exit 1
        fi
    fi
elif ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
    echo "There is no local image named $IMAGE. Build it first, or check the name" >&2
    echo "(docker image ls lists your images)." >&2
    exit 1
fi

docker rm -f "$NAME" >/dev/null 2>&1 || true
docker volume create "$VOLUME" >/dev/null
if ! docker run -d --name "$NAME" -p "${PORT}:7860" \
        -v "${VOLUME}:/genomes" "$IMAGE" >/dev/null; then
    docker rm -f "$NAME" >/dev/null 2>&1 || true
    echo "Could not start the container. If port $PORT is in use, try: $0 -p 8080" >&2
    exit 1
fi

URL="http://localhost:${PORT}"
printf "Starting fourCprimeR "
for _ in $(seq 1 90); do
    if curl -fsS "$URL" 2>/dev/null | grep -q fourCprimeR; then
        echo " ready."
        echo
        echo "  Open:  $URL"
        echo "  Stop:  $0 --stop  (or double-click stop_fourcprimer.command)"
        echo "  Genomes are kept in the Docker volume '$VOLUME'."
        if command -v open >/dev/null 2>&1; then open "$URL"
        elif command -v xdg-open >/dev/null 2>&1; then xdg-open "$URL" >/dev/null 2>&1 || true
        fi
        exit 0
    fi
    if [ "$(docker inspect -f '{{.State.Running}}' "$NAME" 2>/dev/null)" != "true" ]; then
        echo; echo "The container stopped. Its log:" >&2
        docker logs "$NAME" >&2 || true
        exit 1
    fi
    printf "."
    sleep 2
done
echo; echo "The app did not answer on $URL within 3 minutes. Log:" >&2
docker logs --tail 50 "$NAME" >&2 || true
exit 1
