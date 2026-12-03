@echo off
rem Double-click: opens the 1996 first-above-berm editor in a desktop window. Close the window to stop it.
set "PY=%~dp0..\..\..\..\..\..\..\..\..\.venv\Scripts\python.exe"
if not exist "%PY%" set "PY=python"
"%PY%" "%~dp0open_editor.py" --start 1996 --window
pause
