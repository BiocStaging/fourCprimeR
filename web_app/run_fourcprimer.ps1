# Start the fourCprimeR web app in Docker (Windows PowerShell).
#
#   .\run_fourcprimer.ps1               start (or restart) on http://localhost:7860
#   .\run_fourcprimer.ps1 -Port 8080    use another port
#   .\run_fourcprimer.ps1 -Stop         stop the app
#   .\run_fourcprimer.ps1 -NoPull       do not check for a newer image
#   .\run_fourcprimer.ps1 -Image fourcprimer-web   run a locally built image
#
# The same options work with run_fourcprimer.cmd (the double-click launcher),
# e.g.  run_fourcprimer.cmd -Image fourcprimer-web -Port 8080
#
# If Windows refuses to run scripts, start it with:
#   powershell -ExecutionPolicy Bypass -File .\run_fourcprimer.ps1
#
# Genomes you download in the app are kept in the Docker volume
# "fourcprimer-genomes", so they survive restarts and image updates.
# Remove them with:  docker volume rm fourcprimer-genomes
#
# Environment variables:
#   FOURCPRIMER_IMAGE   image to run if -Image is not given (default
#                       ghcr.io/drierlab/fourcprimer-web:latest)
#   FOURCPRIMER_VOLUME  volume name for genomes (default fourcprimer-genomes)

param(
    [int]$Port = 7860,
    [string]$Image = "",
    [switch]$Stop,
    [switch]$NoPull
)

# Docker reports failures through exit codes, which this script checks.
# Do NOT use "Stop" here: Windows PowerShell 5.1 then turns any redirected
# stderr line of a native program ("No such image") into a fatal error.
$ErrorActionPreference = "Continue"
$Published = "ghcr.io/drierlab/fourcprimer-web:latest"
$LocalBuild = "fourcprimer-web"   # the name used in the README's build command
if (-not $Image) {
    $Image = if ($env:FOURCPRIMER_IMAGE) { $env:FOURCPRIMER_IMAGE } else { $Published }
}
$Volume = if ($env:FOURCPRIMER_VOLUME) { $env:FOURCPRIMER_VOLUME } else { "fourcprimer-genomes" }
$Name   = "fourcprimer"

function Invoke-Docker {
    # Run docker, hide its output, return $true on success.
    & docker @args 2>&1 | Out-Null
    return ($LASTEXITCODE -eq 0)
}

if (-not (Get-Command docker -ErrorAction SilentlyContinue)) {
    Write-Host "Docker is not installed. Install Docker Desktop from"
    Write-Host "https://www.docker.com/products/docker-desktop/ and run this again."
    exit 1
}
if (-not (Invoke-Docker info)) {
    Write-Host "Docker is installed but not running. Start Docker Desktop, wait"
    Write-Host "until it says it is running, and run this again."
    exit 1
}

if ($Stop) {
    if (Invoke-Docker container inspect $Name) {
        Invoke-Docker rm -f $Name | Out-Null
        Write-Host "Stopped."
    } else {
        Write-Host "The app was not running."
    }
    exit 0
}

# A name without a registry/owner part (e.g. fourcprimer-web) is a local build.
if (-not $Image.Contains("/")) { $NoPull = $true }

if (-not $NoPull) {
    Write-Host "Checking for the latest image ($Image) ..."
    & docker pull $Image 2>&1 | ForEach-Object { Write-Host $_ }
    if ($LASTEXITCODE -ne 0) {
        if (Invoke-Docker image inspect $Image) {
            Write-Host "Could not pull; using the local copy of $Image."
        } elseif ($Image -eq $Published -and (Invoke-Docker image inspect $LocalBuild)) {
            Write-Host "Using your locally built image $LocalBuild instead."
            $Image = $LocalBuild
        } else {
            Write-Host ""
            Write-Host "Could not get $Image."
            Write-Host "Check your internet connection. If you built the image yourself,"
            Write-Host "name it with -Image, e.g.:  run_fourcprimer.cmd -Image fourcprimer-web"
            exit 1
        }
    }
} elseif (-not (Invoke-Docker image inspect $Image)) {
    Write-Host "There is no local image named $Image. Build it first, or check the name"
    Write-Host "(docker image ls lists your images)."
    exit 1
}

Invoke-Docker rm -f $Name | Out-Null
Invoke-Docker volume create $Volume | Out-Null
$out = & docker run -d --name $Name -p "$($Port):7860" -v "$($Volume):/genomes" $Image 2>&1
if ($LASTEXITCODE -ne 0) {
    $out | ForEach-Object { Write-Host $_ }
    Invoke-Docker rm -f $Name | Out-Null
    Write-Host "Could not start the container. If port $Port is in use, try: .\run_fourcprimer.ps1 -Port 8080"
    exit 1
}

$Url = "http://localhost:$Port"
Write-Host -NoNewline "Starting fourCprimeR "
for ($i = 0; $i -lt 90; $i++) {
    try {
        $r = Invoke-WebRequest -Uri $Url -UseBasicParsing -TimeoutSec 5 -ErrorAction Stop
        if ($r.Content -match "fourCprimeR") {
            Write-Host " ready."
            Write-Host ""
            Write-Host "  Open:  $Url"
            Write-Host "  Stop:  double-click stop_fourcprimer.cmd (or .\run_fourcprimer.ps1 -Stop)"
            Write-Host "  Genomes are kept in the Docker volume '$Volume'."
            Start-Process $Url
            exit 0
        }
    } catch { }
    $running = (& docker inspect -f "{{.State.Running}}" $Name 2>&1 | Select-Object -First 1 | Out-String).Trim()
    if ($running -ne "true") {
        Write-Host ""
        Write-Host "The container stopped. Its log:"
        & docker logs $Name 2>&1 | ForEach-Object { Write-Host $_ }
        exit 1
    }
    Write-Host -NoNewline "."
    Start-Sleep -Seconds 2
}
Write-Host ""
Write-Host "The app did not answer on $Url within 3 minutes. Log:"
& docker logs --tail 50 $Name 2>&1 | ForEach-Object { Write-Host $_ }
exit 1
