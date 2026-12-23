@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
set "PYTHONNOUSERSITE=1"
set "OPENBLAS_NUM_THREADS=1"
set "MPLCONFIGDIR=%CD%\runs\mpl"
set "PYTHONPATH=%CD%\code"
set "PY=python"
if exist "runtime\python.exe" (
    set "PY=runtime\python.exe"
    set "PYTHONHOME=%CD%\runtime"
    set "PYTHONPATH=%CD%\code;%CD%\packages"
)
if not exist "runs" mkdir "runs"
"%PY%" -B -m neutral_atom.rb5000.batch --out runs/acceptance --trials 1000 --workers 4 > runs\rb5000.log 2>&1
if errorlevel 1 (
    type runs\rb5000.log
    exit /b 1
)
type runs\rb5000.log
"%PY%" -B scripts\rb5000_report.py runs/acceptance
exit /b %errorlevel%
