"""GOES-R series source: fetch ABI band-13 (10.3 um) full disk L1b from
anonymous public S3, convert radiance to brightness temperature, and sample
onto the global equirectangular grid.
"""

import logging
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import netCDF4 as nc
from pyproj import CRS, Transformer

from . import config

log = logging.getLogger(__name__)

NAME_RE = re.compile(
    r"OR_ABI-L1b-RadF-M6C13_(?P<sat>G1[689])_s(?P<start>\d{14,15})_"
    r"e(?P<end>\d{14,15})_c(?P<create>\d{14,15})\.nc$")


def _parse_stamp(s):
    # YYYYDDDHHMMSS[.sss compressed to digits]; %f takes the 1-3 trailing
    # millisecond digits when present
    return datetime.strptime(s, "%Y%j%H%M%S%f")


def list_scans(sat_id, bucket, start_dt, end_dt):
    """List available band-13 full-disk scans between two datetimes."""
    prefix = (f"ABI-L1b-RadF/{start_dt:%Y/%j}/{start_dt:%H}/"
              f"OR_ABI-L1b-RadF-M6C13_{sat_id}")
    import urllib.request
    url = (f"https://{bucket}.s3.amazonaws.com/?list-type=2"
           f"&prefix={prefix}&max-keys=100")
    with urllib.request.urlopen(url, timeout=60) as r:
        import xml.etree.ElementTree as ET
        root = ET.fromstring(r.read())
    ns = "{http://s3.amazonaws.com/doc/2006-03-01/}"
    out = []
    for c in root.iter(ns + "Contents"):
        key = c.find(ns + "Key").text
        m = NAME_RE.search(key)
        if not m:
            continue
        start = _parse_stamp(m.group("start"))
        end = _parse_stamp(m.group("end"))
        out.append({"key": key, "start": start.replace(tzinfo=timezone.utc),
                    "end": end.replace(tzinfo=timezone.utc),
                    "size": int(c.find(ns + "Size").text)})
    return out


def pick_scan(sat_id, bucket, now):
    """Newest scan that finished at least SCAN_LATENCY_MIN ago."""
    end = now - timedelta(minutes=config.SCAN_LATENCY_MIN)
    scans = []
    for hours_back in (0, 1):  # look in current and previous hour folder
        t = end - timedelta(hours=hours_back)
        scans += list_scans(sat_id, bucket, t, end)
    cand = [s for s in scans if s["end"] <= end]
    if not cand:
        return None
    cand.sort(key=lambda s: s["end"])
    return cand[-1]


def fetch_scan(sat, scan, dest_dir):
    """Download one scan's netCDF into dest_dir, return local path."""
    import urllib.request
    url = f"https://{sat['bucket']}.s3.amazonaws.com/{scan['key']}"
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    local = dest_dir / Path(scan["key"]).name
    if not local.exists():
        log.info("GET %s (%.1f MB)", url, scan["size"] / 1e6)
        urllib.request.urlretrieve(url, local)
    return local


def read_bt(path):
    """Read one ABI L1b band-13 file -> (brightness temp K as float32,
    pyproj CRS of the native geostationary grid).

    netCDF4 auto-applies scale_factor/add_offset to Rad, x and y, so the
    values come out already in mW m-2 sr-1 (cm-1)-1 and radians."""
    with nc.Dataset(path) as f:
        rad = f["Rad"][:].astype(np.float32)
        fk1 = float(f["planck_fk1"][...])
        fk2 = float(f["planck_fk2"][...])
        bc1 = float(f["planck_bc1"][...])
        bc2 = float(f["planck_bc2"][...])
        proj = f["goes_imager_projection"]
        h = float(proj.perspective_point_height)
        a = float(proj.semi_major_axis)
        b = float(proj.semi_minor_axis)
        lon0 = float(proj.longitude_of_projection_origin)
        x = f["x"][:].astype(np.float64)
        y = f["y"][:].astype(np.float64)
        fill = np.float32(f["Rad"].getncattr("_FillValue")
                          * f["Rad"].scale_factor + f["Rad"].add_offset)

    valid = rad != fill
    with np.errstate(divide="ignore", invalid="ignore"):
        bt = (fk2 / np.log(fk1 / rad + 1.0) - bc1) / bc2
    bt = bt.astype(np.float32)
    bt[~valid] = np.nan

    # Radiance <= 0 -> log blows up; treat as invalid
    bt[rad <= 0] = np.nan

    crs = CRS.from_proj4(
        f"+proj=geos +lon_0={lon0} +h={h} +x_0=0 +y_0=0 "
        f"+a={a} +b={b} +units=m +sweep=x")
    # x/y in the file are radians; geos CRS works in metres
    x_m = x * h
    y_m = y * h
    return bt, crs, x_m, y_m


def sample_to_grid(bt, crs, x_m, y_m, lons, lats, row_chunk=150):
    """Nearest-neighbour sample a geostationary scene onto the target
    lat/lon grid. lons/lats are 1D arrays (degrees). Returns float32
    array (len(lats), len(lons)), NaN outside the disk."""
    rows, cols = len(lats), len(lons)
    out = np.full((rows, cols), np.nan, np.float32)
    tf = Transformer.from_crs(CRS.from_epsg(4326), crs, always_xy=True)
    x0, dx = x_m[0], x_m[1] - x_m[0]
    y0, dy = y_m[0], y_m[1] - y_m[0]
    ny, nx = bt.shape
    for r0 in range(0, rows, row_chunk):
        r1 = min(r0 + row_chunk, rows)
        lon_c, lat_c = np.meshgrid(lons, lats[r0:r1])
        xs, ys = tf.transform(lon_c, lat_c)
        finite = np.isfinite(xs) & np.isfinite(ys)
        xs = np.where(finite, xs, 0.0)
        ys = np.where(finite, ys, 0.0)
        ci = np.round((xs - x0) / dx).astype(np.int64)
        ri = np.round((ys - y0) / dy).astype(np.int64)
        inside = (ci >= 0) & (ci < nx) & (ri >= 0) & (ri < ny)
        inside &= finite
        # Guard against precision loss in the round-trip near disk edge:
        inside &= (np.abs(xs) <= np.abs(x0) * 1.0001) & \
                  (np.abs(ys) <= np.abs(y0) * 1.0001)
        safe_c = np.clip(ci, 0, nx - 1)
        safe_r = np.clip(ri, 0, ny - 1)
        vals = bt[safe_r, safe_c]
        chunk = out[r0:r1, :]
        chunk[inside] = vals[inside]
    return out


def fetch_and_sample(sat_name, sat, now, lons, lats, cache_dir):
    """Full GOES pipeline for one satellite: pick, fetch, read, sample.
    Returns (bt_on_grid, scan_end) or (None, None)."""
    scan = pick_scan(sat["sat_id"], sat["bucket"], now)
    if scan is None:
        log.warning("%s: no fresh scan found", sat_name)
        return None, None
    log.info("%s: scan %s (ends %s)", sat_name, scan["key"], scan["end"])
    local = fetch_scan(sat, scan, cache_dir)
    bt, crs, x_m, y_m = read_bt(local)
    grid = sample_to_grid(bt, crs, x_m, y_m, lons, lats)
    return grid, scan["end"]
