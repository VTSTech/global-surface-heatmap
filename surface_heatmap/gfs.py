"""GFS skin-temperature fill source.

The geostationary disks leave a gap (Europe/Africa/Indian Ocean) and the
polar caps uncovered. This module fills those regions with NOAA GFS
"TMP:surface" (ground/sea surface temperature) so the rendered map is
one contiguous image. GFS runs 4x/day, so the fill is typically 1-8 h
stale - it is an estimate, and `mosaic.composite` feather-blends it in
under the satellite data.

Only a single GRIB2 record (~350 KB) is downloaded per cycle: the .idx
file gives the byte offset of TMP:surface and we use an HTTP range
request. Decoding uses the `eccodes` wheel (bundled binaries, works on
x64 and the Pi's aarch64).
"""

import logging
from datetime import datetime, timedelta, timezone
from urllib.request import Request, urlopen

import numpy as np

log = logging.getLogger(__name__)

BUCKET = "https://noaa-gfs-bdp-pds.s3.amazonaws.com"
# GFS GRIBs appear ~3.3-3.8 h after cycle time; be conservative
PUBLISH_DELAY_H = 3.3
CANDIDATE_STEPS = ("f001", "f003", "f006")


def _newest_cycles(now):
    """Cycle datetimes, newest first, only those likely published."""
    floor = now - timedelta(hours=PUBLISH_DELAY_H)
    out = []
    for back in range(2):  # today and yesterday cover all cycles
        day = (floor - timedelta(days=back)).date()
        for h in (18, 12, 6, 0):
            c = datetime(day.year, day.month, day.day, h,
                         tzinfo=timezone.utc)
            if c <= floor:
                out.append(c)
    return sorted(out, reverse=True)


def _get(url, rng=None):
    req = Request(url, headers={"Range": rng} if rng else {"User-Agent": "surface-heatmap"})
    with urlopen(req, timeout=120) as r:
        return r.read()


def _fetch_record(cycle, lons, lats):
    """Fetch + decode TMP:surface for one cycle, resampled to the grid."""
    for step in CANDIDATE_STEPS:
        day = f"{cycle:%Y%m%d}"
        base = f"{BUCKET}/gfs.{day}/{cycle:%H}/atmos"
        try:
            idx = _get(f"{base}/gfs.t{cycle:%H}z.pgrb2.0p25.{step}.idx") \
                .decode()
        except Exception:
            continue
        rec = None
        for line in idx.splitlines():
            parts = line.split(":")
            if len(parts) > 6 and parts[3] == "TMP" and parts[4] == "surface":
                rec = parts
                break
        if rec is None:
            continue
        start = int(rec[1])
        end = None  # read a generous window; eccodes ignores trailing data
        data = _get(f"{base}/gfs.t{cycle:%H}z.pgrb2.0p25.{step}",
                    rng=f"bytes={start}-{start + 4000000}")
        try:
            grid = _decode(data, lons, lats)
        except Exception:
            log.exception("gfs: decode failed for %s %s", day, step)
            continue
        stamp = cycle + timedelta(hours=int(step[1:]))
        return grid, stamp
    return None, None


def _decode(data, lons, lats):
    import eccodes as ec
    import tempfile
    # the eccodes bindings require a real file (fileno), so land the
    # record in scratch (RAM-backed on the Pi)
    with tempfile.NamedTemporaryFile(suffix=".grib") as tf:
        tf.write(data)
        tf.flush()
        gid = ec.codes_grib_new_from_file(open(tf.name, "rb"))
    if gid is None:
        raise ValueError("no GRIB message in record")
    try:
        vals = ec.codes_get_values(gid).astype(np.float32)  # K
        nlat = ec.codes_get(gid, "numberOfPointsAlongAMeridian")
        nlon = ec.codes_get(gid, "numberOfPointsAlongAParallel")
        if vals.size != nlat * nlon:
            raise ValueError(f"unexpected grid size {vals.size}")
        # regular lat/lon grid: row 0 = lat max, col 0 = lon 0
        vals = vals.reshape(nlat, nlon)
        i = np.round((90.0 - lats) / 0.25).astype(np.int64)
        j = np.round((np.mod(lons, 360.0)) / 0.25).astype(np.int64)
        i = np.clip(i, 0, nlat - 1)
        j = np.clip(j, 0, nlon - 1)
        return vals[np.ix_(i, j)]
    finally:
        ec.codes_release(gid)


def bias_correct(fill, sat, max_offset=4.0):
    """Shift the fill so its mean matches the satellite in overlap areas.

    Guard: overlap zones include lots of clouds (satellite sees cold tops,
    GFS sees the warm ground below), which skews the mean strongly cold.
    Only apply the offset when it is small enough to be a real radiometric
    shift rather than cloud contamination."""
    m = np.isfinite(fill) & np.isfinite(sat)
    if m.sum() < 1000:
        return fill, 0.0
    offset = float(np.mean(sat[m] - fill[m]))
    if abs(offset) > max_offset:
        return fill, 0.0
    return fill + np.float32(offset), offset


def fetch_and_sample(now, lons, lats, sat_grid=None):
    """Newest GFS skin-temp field on the output grid, bias-corrected
    against the current satellite mosaic when available.
    Returns (grid, stamp) or (None, None)."""
    for cycle in _newest_cycles(now):
        grid, stamp = _fetch_record(cycle, lons, lats)
        if grid is not None:
            if sat_grid is not None:
                grid, offset = bias_correct(grid, sat_grid)
                log.info("gfs: cycle %s %s valid %s, bias offset %+.1f K",
                         cycle, "f001-ish", stamp, offset)
            else:
                log.info("gfs: cycle %s valid %s", cycle, stamp)
            return grid, stamp
    log.warning("gfs: no cycle found")
    return None, None
