#!/usr/bin/env bash
# Set up the Python environment and run a first verification cycle.
# Safe to re-run. Does not need root.
set -euo pipefail
cd "$(dirname "$0")/.."

PY=python3

if ! command -v $PY >/dev/null; then
    echo "ERROR: python3 not found" >&2; exit 1
fi

# venv (some Debian/Ubuntu installs lack ensurepip -> bootstrap pip manually)
if [ ! -x .venv/bin/python ]; then
    $PY -m venv --without-pip .venv
fi
if [ ! -x .venv/bin/pip ]; then
    curl -sS https://bootstrap.pypa.io/get-pip.py | .venv/bin/python -q
fi
.venv/bin/pip install -q -r requirements.txt

# pip "already satisfied" says nothing about whether the ecCodes native
# library actually loads - verify the import, not the install
if ! .venv/bin/python -c "import eccodes" 2>/dev/null; then
    echo "WARNING: the ecCodes library failed to import - GFS gap-fill" >&2
    echo "  will be disabled (map still renders, cloud toggle hidden)." >&2
    echo "  Fix: .venv/bin/pip install --force-reinstall eccodeslib" >&2
fi

echo "dependencies OK - running one cycle now (takes ~1-4 min)..."
mkdir -p /dev/shm/surface-heatmap 2>/dev/null || true
.venv/bin/python -m surface_heatmap

echo
echo "Done. Frame written to $(pwd)/output/latest.png"
echo "Preview in a browser:  cd output && python3 -m http.server 8090"
echo "                        -> http://$(hostname -I 2>/dev/null | awk '{print $1}'):8090/"
echo "Recurring runs: see README.md (systemd on the Pi, cron elsewhere)."
