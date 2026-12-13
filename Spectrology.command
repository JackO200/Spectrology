#!/bin/bash
# Double-click launcher: install Spectrology's local Python tools once, then start the app.
set -e
cd "$(dirname "$0")"
trap 'status=$?; if [ "$status" -ne 0 ]; then echo "Spectrology could not finish startup (exit $status). Review the message above."; read -r -p "Press Return to close this window. " _spectrology_wait; fi' EXIT
PYTHON_BIN="$(command -v python3 || true)"
if [ -z "$PYTHON_BIN" ]; then
  echo "Python 3 is required. Install Python 3.10 or newer, then reopen Spectrology.command."
  read -r -p "Press Return to close this window. "
  exit 1
fi
if ! "$PYTHON_BIN" -c 'import sys; raise SystemExit(0 if sys.version_info >= (3,10) else 1)'; then
  echo "Spectrology requires Python 3.10 or newer. Update Python 3 and reopen Spectrology.command."
  exit 1
fi
if [ ! -x .venv/bin/python ]; then
  "$PYTHON_BIN" -m venv .venv
fi
if ! .venv/bin/python -c 'import rasterio, h5py, black' >/dev/null 2>&1; then
  echo "Installing Spectrology's local Python tools and code formatter into the local .venv…"
  .venv/bin/python -m pip install --upgrade pip
  .venv/bin/python -m pip install -r geospatial/requirements.txt
fi
exec .venv/bin/python local/spectrology_local.py --open
