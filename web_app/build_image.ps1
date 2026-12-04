# Build the fourCprimeR web-app image from this repository (Windows).
# The same as build_image.sh, for computers without bash.
#
#   .\build_image.ps1                       # slim image: fourcprimer-web
#   .\build_image.ps1 --build-arg GENOMES=all -t fourcprimer-web:genomes
#
# Double-click build_image.cmd to run it without a terminal. Extra
# arguments go to `docker build`. The Dockerfile expects a build context
# holding fourCprimeR/ (the package) and web_app/ next to each other; this
# script assembles one in a temporary folder.

# Do NOT use "Stop": Windows PowerShell 5.1 then treats docker's progress
# output on stderr as a fatal error. Exit codes are checked instead.
$ErrorActionPreference = "Continue"

if (-not (Get-Command docker -ErrorAction SilentlyContinue)) {
    Write-Host "Docker is not installed. Install Docker Desktop from"
    Write-Host "https://www.docker.com/products/docker-desktop/ and run this again."
    exit 1
}
& docker info 2>&1 | Out-Null
if ($LASTEXITCODE -ne 0) {
    Write-Host "Docker is installed but not running. Start Docker Desktop, wait"
    Write-Host "until it says it is running, and run this again."
    exit 1
}

$repo = Split-Path -Parent $PSScriptRoot
$ctx = Join-Path ([IO.Path]::GetTempPath()) ("fourcprimer-build-" + [guid]::NewGuid())
try {
    New-Item -ItemType Directory -Path "$ctx\fourCprimeR", "$ctx\web_app" | Out-Null
    # Package: the repository root without the app, the workflow and git data.
    Get-ChildItem -Force -LiteralPath $repo |
        Where-Object { $_.Name -notin @("web_app", ".github", ".git", ".DS_Store") -and
                       $_.Name -notlike "*.Rcheck" } |
        ForEach-Object { Copy-Item -LiteralPath $_.FullName -Destination "$ctx\fourCprimeR" -Recurse -Force }
    Get-ChildItem -Force -LiteralPath "$repo\web_app" |
        ForEach-Object { Copy-Item -LiteralPath $_.FullName -Destination "$ctx\web_app" -Recurse -Force }

    $tag = @("-t", "fourcprimer-web")
    if ($args -contains "-t" -or $args -contains "--tag") { $tag = @() }
    Write-Host "Building the image (the first build downloads R and Bioconductor packages) ..."
    & docker build -f "$ctx\web_app\Dockerfile" @tag @args $ctx
    $code = $LASTEXITCODE
} finally {
    Remove-Item -LiteralPath $ctx -Recurse -Force -ErrorAction SilentlyContinue
}
if ($code -ne 0) {
    Write-Host ""
    Write-Host "The build failed (see the messages above)."
    exit $code
}
Write-Host ""
Write-Host "Done. Start the app by double-clicking run_fourcprimer.cmd."
