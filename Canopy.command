#!/bin/bash
# Double-click launcher: install the optional local Rasterio runtime once, then start Canopy.
set -e
cd "$(dirname "$0")"
PYTHON_BIN="$(command -v python3 || true)"
if [ -z "$PYTHON_BIN" ]; then
  echo "Python 3 is required. Install Python 3.10 or newer, then reopen Canopy.command."
  read -r -p "Press Return to close this window. "
  exit 1
fi
if [ ! -x .venv/bin/python ]; then
  "$PYTHON_BIN" -m venv .venv
fi
if ! .venv/bin/python -c 'import rasterio' >/dev/null 2>&1; then
  echo "Installing Canopy's optional Rasterio runtime into the local .venv…"
  .venv/bin/python -m pip install --upgrade pip
  .venv/bin/python -m pip install -r geospatial/requirements.txt
fi
exec .venv/bin/python canopy_local.py --open
