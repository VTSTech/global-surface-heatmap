"""Himawari-9 source: fetch AHI band-13 (10.3 um) full disk HSD files from
the anonymous public S3 bucket noaa-himawari9, parse the JMA HSD format,
calibrate to brightness temperature, and sample onto the global grid.

HSD format reference: satpy.readers.ahi_hsd (all fields little-endian).
Note: navigation correction (block 8, rotational/line shifts) is not
applied - it is sub-pixel at 2 km, far below our 5.5 km output grid.
"""

import bz2
import logging
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path
from urllib.request import urlopen
import xml.etree.ElementTree as ET

import numpy as np
from pyproj import CRS

from . import config
from .goes import sample_to_grid

log = logging.getLogger(__name__)

NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"


def pick_scan(bucket, now):
    """Newest B13 FLDK R20 scan whose 10-min slot ended >= latency ago."""
    t = now - timedelta(minutes=config.SCAN_LATENCY_MIN)
    t = t.replace(second=0, microsecond=0)
    # Himawari scans land on the 10-min grid; round down to :00/:10/...
    t = t - timedelta(minutes=t.minute % 10)
    return t


def fetch_scan(sat, scan_dt, dest_dir):
    """Download the 10 B13 R20 segments for one scan. Returns list of paths."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    base = f"AHI-L1b-FLDK/{scan_dt:%Y/%m/%d/%H%M}"
    url = (f"https://{sat['bucket']}.s3.amazonaws.com/?list-type=2"
           f"&prefix={base}/HS_H09_{scan_dt:%Y%m%d_%H%M}_B13_FLDK_R20&max-keys=20")
    with urlopen(url, timeout=60) as r:
        root = ET.fromstring(r.read())
    keys = [c.find(NS + "Key").text for c in root.iter(NS + "Contents")]
    if not keys:
        return []
    paths = []
    for key in keys:
        local = dest_dir / Path(key).name
        if not local.exists():
            src = f"https://{sat['bucket']}.s3.amazonaws.com/{key}"
            log.info("GET %s", src)
            with urlopen(src, timeout=120) as r, open(local, "wb") as f:
                f.write(r.read())
        paths.append(local)
    return paths


# Header block dtypes (little-endian), from satpy.readers.ahi_hsd
_DTYPE_CAL = np.dtype([
    ("hblock_number", "u1"), ("blocklength", "<u2"),
    ("band_number", "<u2"), ("central_wave_length", "f8"),
    ("valid_number_of_bits_per_pixel", "<u2"),
    ("count_value_error_pixels", "<u2"),
    ("count_value_outside_scan_pixels", "<u2"),
    ("gain_count2rad_conversion", "f8"),
    ("offset_count2rad_conversion", "f8"),
])
_DTYPE_IRCAL = np.dtype([
    ("c0_rad2tb", "f8"), ("c1_rad2tb", "f8"), ("c2_rad2tb", "f8"),
    ("c0_tb2rad", "f8"), ("c1_tb2rad", "f8"), ("c2_tb2rad", "f8"),
    ("speed_of_light", "f8"), ("planck_constant", "f8"),
    ("boltzmann_constant", "f8"), ("spare", "S40"),
])
_DTYPE_PROJ = np.dtype([
    ("hblock_number", "u1"), ("blocklength", "<u2"), ("sub_lon", "f8"),
    ("CFAC", "<u4"), ("LFAC", "<u4"), ("COFF", "f4"), ("LOFF", "f4"),
    ("distance_from_earth_center", "f8"), ("earth_equatorial_radius", "f8"),
    ("earth_polar_radius", "f8"), ("req2_rpol2_req2", "f8"),
    ("rpol2_req2", "f8"), ("req2_rpol2", "f8"), ("coeff_for_sd", "f8"),
    ("resampling_types", "<i2"), ("resampling_size", "<i2"), ("spare", "S40"),
])
_DTYPE_SEGMENT = np.dtype([
    ("hblock_number", "u1"), ("blocklength", "<u2"),
    ("total_number_of_segments", "u1"), ("segment_sequence_number", "u1"),
    ("first_line_number_of_image_segment", "<u2"), ("spare", "S40"),
])


def _walk_headers(raw):
    """Walk the 11 header blocks, return dict with what we need."""
    hdr = {}
    off = 0
    for idx in range(11):
        hblock = raw[off]
        if idx == 9:  # error info block stores its length as u4
            blen = int(np.frombuffer(raw, "<u4", 1, off + 1)[0])
        else:
            blen = int(np.frombuffer(raw, "<u2", 1, off + 1)[0])
        if hblock == 3:
            hdr["proj"] = np.frombuffer(raw, _DTYPE_PROJ, 1, off)[0]
        elif hblock == 5:  # calibration info (block 4 is navigation)
            hdr["cal"] = np.frombuffer(raw, _DTYPE_CAL, 1, off)[0]
            hdr["ircal"] = np.frombuffer(
                raw, _DTYPE_IRCAL, 1, off + _DTYPE_CAL.itemsize)[0]
        elif hblock == 7:
            hdr["segment"] = np.frombuffer(raw, _DTYPE_SEGMENT, 1, off)[0]
        if blen <= 0:
            break
        off += blen
    hdr["header_len"] = off
    return hdr


def read_segment(path):
    """Parse one HSD segment -> (bt float32 [nlines, ncols],
    first_line, geom dict)."""
    raw = bz2.decompress(Path(path).read_bytes())
    hdr = _walk_headers(raw)
    ncols = int(np.frombuffer(raw, "<u2", 1, 282 + 5)[0])   # block2 cols
    nlines = int(np.frombuffer(raw, "<u2", 1, 282 + 7)[0])  # block2 lines
    img = np.frombuffer(raw, "<u2", ncols * nlines, hdr["header_len"])
    img = img.reshape(nlines, ncols)

    cal, ircal, proj = hdr["cal"], hdr["ircal"], hdr["proj"]
    err_count = float(cal["count_value_error_pixels"])
    out_count = float(cal["count_value_outside_scan_pixels"])

    # counts -> radiance (mW/m2/sr/um) -> Planck effective temperature -> TB
    rad = img.astype(np.float32) * np.float32(cal["gain_count2rad_conversion"]) \
        + np.float32(cal["offset_count2rad_conversion"])
    cwl = float(cal["central_wave_length"]) * 1e-6
    c = float(ircal["speed_of_light"])
    h_ = float(ircal["planck_constant"])
    k = float(ircal["boltzmann_constant"])
    a_pl = (h_ * c) / (k * cwl)
    with np.errstate(divide="ignore", invalid="ignore"):
        b_pl = ((2 * h_ * c ** 2) / (rad * 1.0e6 * cwl ** 5)) + 1
        te = a_pl / np.log(b_pl)
    bt = (float(ircal["c0_rad2tb"]) + float(ircal["c1_rad2tb"]) * te
          + float(ircal["c2_rad2tb"]) * te ** 2).astype(np.float32)
    bad = (img.astype(np.float32) == err_count) | (img.astype(np.float32) == out_count)
    bad |= ~np.isfinite(bt)
    bt[bad] = np.nan

    first_line = int(hdr["segment"]["first_line_number_of_image_segment"])
    geom = {
        "ncols": ncols, "nlines": nlines,
        "CFAC": int(proj["CFAC"]), "LFAC": int(proj["LFAC"]),
        "COFF": float(proj["COFF"]), "LOFF": float(proj["LOFF"]),
        "sub_lon": float(proj["sub_lon"]),
        "a": float(proj["earth_equatorial_radius"]) * 1000.0,
        "b": float(proj["earth_polar_radius"]) * 1000.0,
        "h": (float(proj["distance_from_earth_center"])
              - float(proj["earth_equatorial_radius"])) * 1000.0,
    }
    return bt, first_line, geom


def _angle_step(fac):
    """Pixel angular step in radians; auto-detect degree-scaled CFAC/LFAC."""
    step = 2.0 ** 16 / fac
    if step > 1e-3:  # degree-scaled factor (2 km step is ~3.2e-3 deg)
        step = np.deg2rad(step)
    return step


def read_full_disk(paths):
    """Parse all 10 segments, stitch -> (bt, crs, x_m, y_m) like goes.read_bt."""
    segs = sorted((read_segment(p) for p in paths), key=lambda t: t[1])
    nlines_total = max(s[1] - 1 + s[0].shape[0] for s in segs)
    ncols = segs[0][0].shape[1]
    bt = np.full((nlines_total, ncols), np.nan, np.float32)
    # first_line_number_of_image_segment is 1-based
    for s, (b, fl, _) in enumerate(segs):
        bt[fl - 1:fl - 1 + b.shape[0], :] = b
    g = segs[0][2]
    # sanity: all segments must agree on projection
    for _, _, gg in segs[1:]:
        assert gg == g, f"segment projection mismatch: {gg} vs {g}"

    col_step = _angle_step(g["CFAC"])
    row_step = _angle_step(g["LFAC"])
    n_rows, n_cols = bt.shape
    # 0-based pixel i center -> angle (rad). Convention per satpy
    # ahi_hsd: x grows with column; the line axis is negated relative to
    # GOES (row 0 is the northernmost line, y decreases with row).
    x_rad = (np.arange(n_cols) + 0.5 - g["COFF"]) * col_step
    y_rad = (g["LOFF"] - 0.5 - np.arange(n_rows)) * row_step
    crs = CRS.from_proj4(
        f"+proj=geos +lon_0={g['sub_lon']} +h={g['h']} +x_0=0 +y_0=0 "
        f"+a={g['a']} +b={g['b']} +units=m +sweep=x")
    x_m = x_rad * g["h"]
    y_m = y_rad * g["h"]
    return bt, crs, x_m, y_m


def fetch_and_sample(sat_name, sat, now, lons, lats, cache_dir):
    """Full Himawari pipeline for one scan time.
    Returns (bt_on_grid, scan_dt) or (None, None)."""
    scan_dt = pick_scan(sat["bucket"], now)
    log.info("%s: scan slot %s", sat_name, scan_dt)
    paths = fetch_scan(sat, scan_dt, Path(cache_dir))
    if len(paths) < 10 and paths:
        log.warning("%s: only %d/10 segments found", sat_name, len(paths))
    if not paths:
        # the bucket uploads bands progressively (B01 first, B13 minutes
        # later), so walk back up to 30 minutes to find a usable slot
        for back in (10, 20, 30):
            alt = scan_dt - timedelta(minutes=back)
            paths = fetch_scan(sat, alt, Path(cache_dir))
            if paths:
                log.info("%s: newest slot incomplete, using %s",
                         sat_name, alt)
                scan_dt = alt
                break
    if not paths:
        log.warning("%s: no data available", sat_name)
        return None, None
    bt, crs, x_m, y_m = read_full_disk(paths)
    grid = sample_to_grid(bt, crs, x_m, y_m, lons, lats)
    return grid, scan_dt
