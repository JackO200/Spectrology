@echo off
REM Double-click launcher: install Rasterio once into a local venv, then start Canopy.
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 (
  echo Python 3 is required. Install Python 3.10 or newer and reopen Canopy.bat.
  pause
  exit /b 1
)
if not exist .venv\Scripts\python.exe py -3 -m venv .venv
.venv\Scripts\python.exe -c "import rasterio" >nul 2>nul
if errorlevel 1 (
  echo Installing Canopy's optional Rasterio runtime into the local .venv...
  .venv\Scripts\python.exe -m pip install --upgrade pip
  .venv\Scripts\python.exe -m pip install -r geospatial\requirements.txt
  if errorlevel 1 (
    echo Rasterio installation failed. Check the terminal message and try again.
    pause
    exit /b 1
  )
)
.venv\Scripts\python.exe canopy_local.py --open
pause
