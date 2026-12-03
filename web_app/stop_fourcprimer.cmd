@echo off
rem Double-click to stop the fourCprimeR web app (Windows).
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_fourcprimer.ps1" -Stop
echo.
pause
