"""Global surface heatmap - configuration.

All sizes are tuned for a Raspberry Pi 5 with 32 GB SD card, 20-minute cycle.
"""

from pathlib import Path

# --- Output grid -----------------------------------------------------------
# Global equirectangular grid. 0.05 deg = 7200x3600 (~5.5 km at equator).
GRID_RES_DEG = 0.05
GRID_LON0 = -180.0
GRID_LAT0 = 90.0  # top row is +90

# --- Sources ---------------------------------------------------------------
# GOES: anonymous public S3. Himawari: anonymous public S3 (noaa-himawari9).
# Meteosat: requires a free EUMETSAT Data Store account (not implemented yet).
GOES_SATS = {
    "goes19": {"bucket": "noaa-goes19", "sat_id": "G19", "lon0": -75.0,
               "height": 35786023.0, "lat_ss": 0.0},
    "goes18": {"bucket": "noaa-goes18", "sat_id": "G18", "lon0": -137.0,
               "height": 35786023.0, "lat_ss": 0.0},
}
HIMAWARI_SATS = {
    "himawari9": {"bucket": "noaa-himawari9", "lon0": 140.7,
                  "height": 35785863.0, "lat_ss": 0.0},
}
METEOSAT_SATS = {
    # Meteosat-12 (MTG-I1), FCI. Needs EUMETSAT Data Store API token.
    "meteosat12": {"lon0": 0.0, "height": 35785873.0, "lat_ss": 0.0},
}

# Data lands on AWS ~1-3 min after scan end; the systemd timer fires at
# :06/:26/:46 and we accept scans that finished at least this long ago.
SCAN_LATENCY_MIN = 5

# --- Rendering -------------------------------------------------------------
# Brightness temperature range (K) for the color scale.
BT_MIN = 180.0   # deep cold (overshooting tops)
BT_MAX = 330.0   # hot desert surface

# Fill the gap between satellite disks (Europe/Africa/Indian Ocean) and
# the polar caps with GFS skin temperature (runs 4x/day, ~350 KB download,
# needs the `eccodes` package). Real model data, feathered in under the
# satellites - set False for satellite-only rendering.
GFS_FILL = True

# --- Output / retention ----------------------------------------------------
OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
KEEP_PNG_DAYS = 14      # per-frame PNGs

# --- Working directory -----------------------------------------------------
# Scratch space for downloaded scans and intermediate arrays. /dev/shm is
# RAM-backed on the Pi: zero SD-card wear (falls back to a temp dir).
WORK_DIR = Path("/dev/shm/surface-heatmap")
