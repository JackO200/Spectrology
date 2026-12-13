@echo off
REM Double-click launcher: install Spectrology's local Python tools once, then start the app.
setlocal
cd /d "%~dp0"
set "PYTHON_CMD="
where py >nul 2>nul && set "PYTHON_CMD=py -3"
if not defined PYTHON_CMD (
  where python >nul 2>nul && set "PYTHON_CMD=python"
)
if not defined PYTHON_CMD (
  echo Python 3.10 or newer is required. Install it from python.org and reopen Spectrology.bat.
  pause
  exit /b 1
)
%PYTHON_CMD% -c "import sys; raise SystemExit(0 if sys.version_info >= (3,10) else 1)"
if errorlevel 1 (
  echo Spectrology requires Python 3.10 or newer. Update Python and reopen Spectrology.bat.
  pause
  exit /b 1
)
if not exist .venv\Scripts\python.exe %PYTHON_CMD% -m venv .venv
if errorlevel 1 (
  echo Could not create Spectrology's local Python environment.
  pause
  exit /b 1
)
.venv\Scripts\python.exe -c "import rasterio, h5py, black" >nul 2>nul
if errorlevel 1 (
  echo Installing Spectrology's local Python tools and code formatter into the local .venv...
  .venv\Scripts\python.exe -m pip install --upgrade pip
  .venv\Scripts\python.exe -m pip install -r geospatial\requirements.txt
  if errorlevel 1 (
    echo Rasterio installation failed. Check the terminal message and try again.
    pause
    exit /b 1
  )
)
.venv\Scripts\python.exe local\spectrology_local.py --open
if errorlevel 1 pause
pause
