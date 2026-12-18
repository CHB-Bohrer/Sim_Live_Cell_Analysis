@echo off
rem Run any command inside the `simlive` conda env, from any prompt (no activation needed).
rem   scripts\run.cmd python scripts\view_run.py <results_dir>\runs\demo
rem   scripts\run.cmd pytest -m gpu
rem Data, results and documents live outside the git repo; their locations come from local_paths.yaml in the repo root
rem (see local_paths.example.yaml; check them with: scripts\run.cmd python tools\paths.py --check).
rem SIMLIVE_DATA, if set, overrides data_dir, results_dir and documents_dir (one folder for all).
rem The only path here is the conda install itself (needed before Python can read local_paths.yaml).
if not exist "%USERPROFILE%\miniforge3\condabin\conda.bat" (
  echo Miniforge not found at %USERPROFILE%\miniforge3. See README.md "Setup".
  exit /b 1
)
call "%USERPROFILE%\miniforge3\condabin\conda.bat" activate simlive || exit /b 1
%*
