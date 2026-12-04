@echo off
rem Double-click to build the fourCprimeR web-app image (see build_image.ps1).
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0build_image.ps1" %*
echo.
pause
