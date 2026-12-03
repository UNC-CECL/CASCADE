@echo off
rem Double-click: opens the 2009 first-above-berm editor in your browser. Close this window to stop it.
set "PY=%~dp0..\..\..\..\..\..\..\..\..\.venv\Scripts\python.exe"
if not exist "%PY%" set "PY=python"
"%PY%" "%~dp0open_editor.py" --start 2009
pause
