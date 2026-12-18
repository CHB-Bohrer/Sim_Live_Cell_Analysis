@echo off
rem Keeps the narrated tutorial in step with the dashboard. Details: docs\tutorial\UPDATING.md
rem   update.cmd            what is out of date + a check of every sentence
rem   update.cmd all        re-take stale screenshots, record edited sentences, check
rem The screenshot venv is `tutorial_venv` in local_paths.yaml (or set TUTORIAL_PY to a python.exe that has playwright).
setlocal
set "PY=%TUTORIAL_PY%"
if "%PY%"=="" (
  for /f "usebackq delims=" %%V in (`call "%~dp0..\run.cmd" python "%~dp0..\..\tools\paths.py" --get tutorial_venv`) do set "PY=%%V\Scripts\python.exe"
)
if not exist "%PY%" (
  echo No Python with playwright at "%PY%"
  echo Make one:  python -m venv ^<tutorial_venv^>   then   ^<tutorial_venv^>\Scripts\pip install playwright imageio-ffmpeg
  echo and set tutorial_venv in local_paths.yaml, or set TUTORIAL_PY to a python.exe that has playwright.
  exit /b 1
)
"%PY%" "%~dp0update_tutorial.py" %*
