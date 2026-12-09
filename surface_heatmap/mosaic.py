"""Grid construction, multi-satellite blending, colormap rendering."""

import json
import logging
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from . import config

log = logging.getLogger(__name__)

ASSETS = Path(__file__).resolve().parent / "assets"

# IR palette: (temperature K, R, G, B). Classic satellite IR enhancement:
# purple/blue = cold cloud tops, yellow/orange/red = warm surface.
_PALETTE = [
    (180.0, 40, 0, 80),
    (200.0, 70, 20, 130),
    (220.0, 30, 60, 190),
    (235.0, 40, 120, 220),
    (250.0, 60, 180, 230),
    (262.0, 90, 210, 170),
    (273.0, 160, 225, 110),
    (283.0, 230, 230, 90),
    (293.0, 245, 190, 60),
    (303.0, 240, 130, 40),
    (313.0, 220, 60, 30),
    (322.0, 170, 20, 20),
    (330.0, 120, 10, 30),
]


def build_grid():
    """1D lon/lat axes (cell centers) of the global output grid."""
    nlon = int(round(360.0 / config.GRID_RES_DEG))
    nlat = int(round(180.0 / config.GRID_RES_DEG))
    lons = config.GRID_LON0 + (np.arange(nlon) + 0.5) * config.GRID_RES_DEG
    lats = config.GRID_LAT0 - (np.arange(nlat) + 0.5) * config.GRID_RES_DEG
    return lons.astype(np.float64), lats.astype(np.float64)


def blend(grids, sub_lons, lons, lats):
    """Weighted-average several sampled grids. Weight = cos(zenith) so
    nadir views dominate; disk-edge limb pixels (zenith > ~81 deg, slant
    path distortion and streak artifacts) are dropped entirely.
    sub_lons: satellite subpoint longitudes, same order as grids."""
    lons2 = np.deg2rad(lons)[None, :]
    lats2 = np.deg2rad(lats)[:, None]
    num = np.zeros((len(lats), len(lons)), np.float64)
    den = np.zeros_like(num)
    for g, slon in zip(grids, sub_lons):
        valid = np.isfinite(g)
        # 0.2 ~ zenith 78.4 deg: trims the ragged disk rim (the disks only
        # reach +-75 deg longitude at the equator, so nothing useful lost)
        w = np.cos(lats2) * np.cos(lons2 - np.deg2rad(slon))
        w = np.where(valid & (w >= 0.2), w, 0.0)
        num += np.nan_to_num(g, nan=0.0).astype(np.float64) * w
        den += w
    out = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan)
    return out.astype(np.float32)


def composite(base, fill, feather_deg=1.5):
    """Blend a fill grid (e.g. GFS estimate) underneath a satellite grid.
    Feathering: the fill's alpha is a smooth ramp over feather_deg from
    the satellite-coverage boundary, so real data always wins and the
    transition is seamless."""
    rows, cols = base.shape
    cell = config.GRID_RES_DEG
    k = max(1, int(round(feather_deg / cell)))
    sat = np.isfinite(base).astype(np.float64)
    # box-blur the satellite mask along the longitude axis (the fill
    # boundaries between disks are mostly meridians)
    csum = np.cumsum(np.pad(sat, ((0, 0), (k, k)), mode="edge"), axis=1)
    blurred = (csum[:, 2 * k:] - csum[:, :-2 * k]) / (2 * k)
    a_fill = 1.0 - np.clip(blurred, 0.0, 1.0)
    num = (np.nan_to_num(base, nan=0.0) * (1.0 - a_fill)
           + np.nan_to_num(fill, nan=0.0) * a_fill)
    den = (np.isfinite(base) * (1.0 - a_fill)
           + np.isfinite(fill) * a_fill)
    out = np.where(den > 1e-9, num / np.maximum(den, 1e-9), np.nan)
    return out.astype(np.float32)


def _build_lut():
    # 255 color entries; palette index 255 is reserved for "no data"
    stops_t = np.array([p[0] for p in _PALETTE])
    stops_rgb = np.array([p[1:] for p in _PALETTE], np.float64)
    n = 255
    ts = np.linspace(config.BT_MIN, config.BT_MAX, n)
    lut = np.empty((n, 3), np.uint8)
    for i in range(3):
        lut[:, i] = np.clip(np.interp(ts, stops_t, stops_rgb[:, i]), 0, 255)
    return lut


_LUT = None
_NODATA = 255


def _quantize(bt):
    """Map BT grid to palette indices (255 = no data)."""
    global _LUT
    if _LUT is None:
        _LUT = _build_lut()
    n = _LUT.shape[0]  # 255
    idx = ((bt - config.BT_MIN) / (config.BT_MAX - config.BT_MIN)
           * (n - 1)).round()
    valid = np.isfinite(idx) & (idx >= 0) & (idx <= n - 1)
    idx = np.clip(np.where(valid, idx, _NODATA), 0, _NODATA)
    return idx.astype(np.uint8), valid


def render_png(bt, path):
    """Color-map the BT grid to an RGBA PNG (transparent = no data)."""
    idx, valid = _quantize(bt)
    rgb = _LUT[np.where(valid, idx, 0)]  # 255 = no data, keep out of LUT
    rgba = np.dstack([rgb, np.where(valid, 255, 0).astype(np.uint8)])
    img = Image.fromarray(rgba, "RGBA")
    img = _overlay_coastlines(img)
    img = img.quantize(colors=255, method=Image.Quantize.FASTOCTREE)
    img.save(path, "PNG", optimize=True)
    return path


def render_index_png(bt, path):
    """Grayscale PNG of palette indices for the web cursor readout.
    Same quantization as the color render (index 255 = no data), but
    without the coastline overlay so every pixel is queryable."""
    idx, _ = _quantize(bt)
    Image.fromarray(idx, "L").save(path, "PNG", optimize=True)
    return path


def ground_view(sat, fill, tol=5.0):
    """Cloud-free estimate: satellite where it agrees with the model
    (clear sky, |sat - model| <= tol), GFS skin temperature where the
    satellite reads colder (cloud tops block the surface) or has no
    coverage."""
    out = np.where(np.isfinite(fill), fill, np.nan).astype(np.float32)
    clear = (np.isfinite(sat) & np.isfinite(fill)
             & (np.abs(sat - fill) <= tol))
    out = np.where(clear, sat, out).astype(np.float32)
    return out


def lut_temperatures():
    """Temperature (K) of each palette index, for the web widget."""
    global _LUT
    if _LUT is None:
        _LUT = _build_lut()
    n = _LUT.shape[0]
    return np.linspace(config.BT_MIN, config.BT_MAX, n)


# (asset, RGBA, width factor) - drawn strongest first, faintest last
_BOUNDARY_LAYERS = [
    ("coastline_110m.json", (25, 25, 25, 140), 1.0),
    ("ne_50m_admin_0_boundary_lines_land.json", (45, 45, 55, 110), 1.0),
    ("ne_50m_admin_1_states_provinces_lines.json", (65, 65, 75, 70), 1.0),
]


def _overlay_coastlines(img):
    """Draw coastlines, country borders and province/state lines
    (Natural Earth, bundled in assets). Missing layers are skipped."""
    res = config.GRID_RES_DEG
    lw = 1 if res > 0.02 else 2
    draw = ImageDraw.Draw(img)
    for fname, color, wf in _BOUNDARY_LAYERS:
        geojson = ASSETS / fname
        if not geojson.exists():
            continue
        with open(geojson) as f:
            gj = json.load(f)
        for feat in gj["features"]:
            geom = feat["geometry"]
            lines = (geom["coordinates"] if geom["type"] == "MultiLineString"
                     else [geom["coordinates"]])
            for line in lines:
                pts = [((lon + 180.0) / res - 0.5, (90.0 - lat) / res - 0.5)
                       for lon, lat in line]
                draw.line(pts, fill=color, width=max(1, round(lw * wf)),
                          joint="curve")
    return img
