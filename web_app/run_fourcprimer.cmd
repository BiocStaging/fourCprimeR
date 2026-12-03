@echo off
rem Double-click to start the fourCprimeR web app in Docker (Windows).
rem Runs run_fourcprimer.ps1 from this folder; extra arguments are passed on
rem (for example:  run_fourcprimer.cmd -Port 8080).
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_fourcprimer.ps1" %*
echo.
pause
