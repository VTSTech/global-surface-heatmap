"""Global surface heatmap - main pipeline entry point.

One cycle: fetch the freshest GOES-19/GOES-18/Himawari-9 band-13 scans,
reproject to a global 0.05 deg grid, blend, render a PNG heatmap, prune
old frames. Designed to run every 20 minutes under a systemd timer.
"""

import argparse
import logging
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from . import config, goes, himawari, mosaic

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(name)s: %(message)s")
log = logging.getLogger("heatmap")


def run_cycle(out_dir, work_dir, now):
    t0 = time.monotonic()
    lons, lats = mosaic.build_grid()
    grids, sub_lons, stamps = [], [], []

    for name, sat in config.GOES_SATS.items():
        try:
            g, st = goes.fetch_and_sample(name, sat, now, lons, lats,
                                          work_dir / name)
            if g is not None:
                grids.append(g)
                sub_lons.append(sat["lon0"])
                stamps.append(st)
        except Exception:
            log.exception("%s: failed", name)

    for name, sat in config.HIMAWARI_SATS.items():
        try:
            g, st = himawari.fetch_and_sample(name, sat, now, lons, lats,
                                              work_dir / name)
            if g is not None:
                grids.append(g)
                sub_lons.append(sat["lon0"])
                stamps.append(st)
        except Exception:
            log.exception("%s: failed", name)

    import os
    if os.environ.get("EUMETSAT_TOKEN"):
        from . import eumetsat
        for name, sat in config.METEOSAT_SATS.items():
            try:
                g, st = eumetsat.fetch_and_sample(name, sat, now, lons, lats,
                                                  work_dir / name)
                if g is not None:
                    grids.append(g)
                    sub_lons.append(sat["lon0"])
                    stamps.append(st)
            except Exception:
                log.exception("%s: failed", name)

    if not grids:
        log.error("no satellite data available this cycle")
        return 1

    sat = mosaic.blend(grids, sub_lons, lons, lats)

    fill = None
    if config.GFS_FILL:
        try:
            from . import gfs
            fill, _ = gfs.fetch_and_sample(now, lons, lats, sat_grid=sat)
        except Exception:
            log.exception("gfs fill failed (continuing without)")

    # two views of the same moment:
    #  - "clouds"  : satellite data, gap/poles feather-filled with GFS
    #  - "ground"  : cloud-free estimate - satellite where it agrees with
    #                the model (clear sky), GFS skin temp where clouds
    #                (or coverage) disagree with it
    clouds = sat
    ground = sat
    has_ground = False
    if fill is not None:
        clouds = mosaic.composite(sat, fill, feather_deg=1.5)
        ground = mosaic.ground_view(sat, fill, tol=5.0)
        has_ground = True

    frame_dt = max(stamps)
    # name frames on the 10-minute slot grid (GOES stamps are scan end
    # times like 03:09:52; Himawari slots start at :x0)
    frame_dt = frame_dt.replace(minute=(frame_dt.minute // 10) * 10,
                                second=0, microsecond=0)
    out_dir = Path(out_dir)
    frame_dir = out_dir / f"{frame_dt:%Y/%m/%d}"
    frame_dir.mkdir(parents=True, exist_ok=True)
    frame = frame_dir / f"{frame_dt:%H%M}.png"
    mosaic.render_png(clouds, frame)
    mosaic.render_index_png(clouds, frame_dir / f"{frame_dt:%H%M}_idx.png")
    shutil.copyfile(frame, out_dir / "latest.png")
    shutil.copyfile(frame_dir / f"{frame_dt:%H%M}_idx.png",
                    out_dir / "latest_idx.png")
    if has_ground:
        mosaic.render_png(ground, out_dir / "latest_ground.png")
        mosaic.render_index_png(ground, out_dir / "latest_ground_idx.png")
    write_index(out_dir, frame_dt, has_ground)
    copy_gazetteer(out_dir)

    prune(out_dir, now)
    clear_cache(work_dir)

    dt = time.monotonic() - t0
    n_frames = len(list(out_dir.glob("????/??/??/*.png")))
    log.info("cycle done in %.1f s -> %s (%d frames on disk)",
             dt, frame, n_frames)
    return 0


def copy_gazetteer(out_dir):
    """Serve the bundled city gazetteer next to the frames (write-once:
    only re-copy when the source changed, to spare the SD card)."""
    src = Path(__file__).resolve().parent / "assets" / "cities.json"
    dst = Path(out_dir) / "cities.json"
    if not src.exists():
        return
    if not dst.exists() or dst.stat().st_size != src.stat().st_size:
        shutil.copyfile(src, dst)


def write_index(out_dir, frame_dt, has_ground=True):
    """Regenerate the index page: a zoomable Leaflet map over latest.png
    with a cursor temperature readout, cloud-layer toggle, and
    auto-updating in place."""
    frames = [f for f in sorted(out_dir.glob("????/??/??/*.png"),
                                reverse=True)[:96]
              if "_idx" not in f.name][:48]
    items = "\n".join(
        f'<a class="f" href="{f.relative_to(out_dir)}">{f.stem} '
        f'<small>{f.parent.name}</small></a>' for f in frames)
    # CSS legend gradient mirroring mosaic._PALETTE over BT_MIN..BT_MAX
    tmin, tmax = config.BT_MIN, config.BT_MAX
    stops = ", ".join(
        f"rgb({r},{g},{b}) {(t - tmin) / (tmax - tmin) * 100:.0f}%"
        for t, r, g, b in mosaic._PALETTE)
    temps_js = ", ".join(f"{t:.2f}" for t in mosaic.lut_temperatures())
    html = f"""<!doctype html>
<html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Global Surface Heatmap</title>
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css">
<style>
  body {{ background:#0b0b0f; color:#ddd; font-family:sans-serif;
         margin:0; display:flex; flex-direction:column; height:100vh; }}
  header {{ padding:0.5em 1em; display:flex; align-items:center;
            justify-content:space-between; gap:1em; flex-wrap:wrap; }}
  h1 {{ font-size:1.1em; margin:0; }}
  #stamp {{ color:#888; font-weight:normal; }}
  #map {{ flex:1; background:#0b0b0f; min-height:0; }}
  #legend {{ display:flex; align-items:center; gap:0.5em; font-size:0.85em;
             color:#999; }}
  #scale {{ width:180px; height:12px; border-radius:3px;
            background:linear-gradient(90deg, {stops});
            border:1px solid #333; }}
  #readout {{ position:absolute; left:0; top:0; z-index:1000;
              background:rgba(10,10,18,0.88); border:1px solid #333;
              border-radius:6px; padding:6px 10px; font-family:ui-monospace,
              monospace; font-size:0.9em; color:#cde; pointer-events:none;
              white-space:nowrap; display:none; }}
  #readout .t {{ color:#ffd27a; font-weight:bold; }}
  #readout .nodata {{ color:#888; }}
  footer {{ padding:0.5em 1em; }}
  .f {{ display:inline-block; margin:2px 4px; padding:2px 8px;
        background:#1c1c28; border-radius:4px; color:#8ab;
        text-decoration:none; font-size:0.85em; }}
  .f:hover {{ background:#2a2a3a; }}
  .leaflet-container {{ background:#000; }}
  #cloudToggle {{ padding:4px 12px; background:#1c1c28; color:#8ab;
                  border:1px solid #333; border-radius:5px; cursor:pointer;
                  font-size:0.9em; }}
  #cloudToggle:hover {{ background:#2a2a3a; }}
  #cloudToggle .st {{ color:#ffd27a; font-weight:bold; }}
</style></head><body>
<header>
  <h1>Global Surface Heatmap <span id="stamp">{frame_dt:%Y-%m-%d %H:%M} UTC</span></h1>
  <div id="legend"><span>{tmin:.0f}&thinsp;K</span><div id="scale"></div><span>{tmax:.0f}&thinsp;K</span></div>
  <button id="cloudToggle"{' style="display:none"' if not has_ground else ''}>☁ cloud tops: <span class="st">on</span></button>
</header>
<div id="map"><div id="readout"></div></div>
<footer>
  <small style="color:#999">GOES-19/18 + Himawari-9 10.3&thinsp;&micro;m brightness temperature
  (satellite where available, GFS skin-temp estimate feathered in elsewhere).
  Blue = cold cloud tops, red = hot surface. Readout matches the displayed
  color (~0.6&thinsp;K steps). City data: GeoNames (CC-BY 4.0).</small><br>
  <details style="margin-top:4px"><summary style="cursor:pointer;color:#8ab">Recent frames</summary>
  <p>{items}</p></details>
</footer>
<script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"></script>
<script>
const bounds = [[-90, -180], [90, 180]];
const map = L.map('map', {{
  crs: L.CRS.EPSG4326,
  minZoom: 1, maxZoom: 10,
  attributionControl: false,
}});
L.control.scale({{imperial: false}}).addTo(map);
map.fitBounds(bounds);
const overlay = L.imageOverlay('latest.png', bounds, {{interactive: false}}).addTo(map);

// --- cloud layer toggle ---------------------------------------------
let cloudsOn = true, frameT = {int(frame_dt.timestamp())};
function loadIdx(base) {{
  fetch(base + '?t=' + frameT).then(r => r.blob()).then(b => createImageBitmap(b)).then(bmp => {{
    idxW = bmp.width; idxH = bmp.height;
    const c = document.createElement('canvas');
    c.width = idxW; c.height = idxH;
    const ctx = c.getContext('2d', {{willReadFrequently: true}});
    ctx.drawImage(bmp, 0, 0);
    idxData = ctx.getImageData(0, 0, idxW, idxH).data;
  }});
}}
function applyLayer() {{
  overlay.setUrl((cloudsOn ? 'latest.png' : 'latest_ground.png') + '?t=' + frameT);
  loadIdx(cloudsOn ? 'latest_idx.png' : 'latest_ground_idx.png');
  document.querySelector('#cloudToggle .st').textContent = cloudsOn ? 'on' : 'off';
}}
document.getElementById('cloudToggle').addEventListener('click', () => {{
  cloudsOn = !cloudsOn;
  applyLayer();
}});

// --- cursor temperature readout ------------------------------------
const TEMPS = [{temps_js}];   // one K value per palette index; 255 = no data
let idxData = null, idxW = 0, idxH = 0;
loadIdx('latest_idx.png');

// --- nearest city / state / country (offline GeoNames gazetteer) ----
let cities = null, buckets = null;
fetch('cities.json').then(r => r.json()).then(d => {{
  cities = d.cities;
  buckets = {{}};
  cities.forEach((c, i) => {{
    const k = Math.floor(c[3] / 200) + '_' + Math.floor(c[4] / 200);
    (buckets[k] = buckets[k] || []).push(i);
  }});
}});
function compass(a) {{
  const d = ((a * 180 / Math.PI) + 360) % 360;
  return ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'][Math.round(d / 45) % 8];
}}
function nearestCity(lat, lon) {{
  if (!cities) return null;
  const gy = Math.floor(lat * 100 / 200), gx = Math.floor(lon * 100 / 200);
  let best = -1, bestD = Infinity;
  for (let ring = 0; ring <= 4; ring++) {{
    if (bestD < (ring * 222) ** 2) break;   // can't beat it further out
    for (let dy = -ring; dy <= ring; dy++) {{
      for (let dx = -ring; dx <= ring; dx++) {{
        if (Math.max(Math.abs(dy), Math.abs(dx)) !== ring) continue;
        const b = buckets[(gy + dy) + '_' + (gx + dx)];
        if (!b) continue;
        for (const i of b) {{
          const c = cities[i];
          const dyk = (c[3] / 100 - lat) * 111.32;
          const dxk = (c[4] / 100 - lon) * 111.32 * Math.cos(lat * Math.PI / 180);
          const d2 = dyk * dyk + dxk * dxk;
          if (d2 < bestD) {{ bestD = d2; best = i; }}
        }}
      }}
    }}
  }}
  if (best < 0 || bestD > 300 * 300) return null;
  const c = cities[best];
  const where = [c[0], c[1], c[2]].filter(Boolean).join(', ');
  const distKm = Math.sqrt(bestD);
  if (distKm <= 25) return where;
  // phrase as "cursor relative to city": bearing from the CITY back to
  // the cursor (opposite of cursor->city)
  const dir = compass(Math.atan2((lon * 100 - c[4]) / 100,
                                 (lat * 100 - c[3]) / 100));
  const d = distKm < 10 ? distKm.toFixed(1) : Math.round(distKm);
  return d + ' km ' + dir + ' of ' + where;
}}
const out = document.getElementById('readout');
map.on('mousemove', e => {{
  const ll = e.latlng.wrap();
  const pos = Math.abs(ll.lat).toFixed(2) + (ll.lat >= 0 ? '\\u00b0N ' : '\\u00b0S ')
          + Math.abs(ll.lng).toFixed(2) + (ll.lng >= 0 ? '\\u00b0E' : '\\u00b0W');
  let tempHtml;
  if (!idxData) {{ tempHtml = 'loading...'; }}
  else {{
    const col = Math.min(idxW - 1, Math.max(0, Math.round((ll.lng + 180) / 0.05)));
    const row = Math.min(idxH - 1, Math.max(0, Math.round((90 - ll.lat) / 0.05)));
    const idx = idxData[(row * idxW + col) * 4];
    if (idx === 255) tempHtml = '<span class="nodata">no data</span>';
    else {{
      const K = TEMPS[idx];
      tempHtml = '<span class="t">' + K.toFixed(1) + ' K</span> \\u00b7 '
            + (K - 273.15).toFixed(1) + ' \\u00b0C';
    }}
  }}
  out.innerHTML = pos + ' \\u00b7 ' + tempHtml;
  const city = nearestCity(ll.lat, ll.lng);
  if (city) out.innerHTML += '<br><small>' + city + '</small>';
  // follow the cursor, flipping sides near the map edges
  const p = e.containerPoint, size = map.getSize();
  out.style.display = 'block';
  const w = out.offsetWidth, h = out.offsetHeight;
  const flipX = p.x + 16 + w > size.x, flipY = p.y + 18 + h > size.y;
  out.style.left = (flipX ? p.x - w - 12 : p.x + 16) + 'px';
  out.style.top = (flipY ? p.y - h - 10 : p.y + 18) + 'px';
}});
map.on('mouseout', () => {{ out.style.display = 'none'; }});

// swap in the newest frame without losing zoom/pan position
let last = frameT;
setInterval(async () => {{
  const r = await fetch('latest.png', {{method: 'HEAD'}});
  const t = new Date(r.headers.get('Last-Modified')).getTime() / 1000;
  if (t > last) {{ last = t; frameT = t; applyLayer(); }}
}}, 60000);
</script>
</body></html>"""
    (out_dir / "index.html").write_text(html)


def prune(out_dir, now):
    """Delete frames older than KEEP_PNG_DAYS."""
    cutoff = (now - timedelta_days(config.KEEP_PNG_DAYS)).timestamp()
    removed = 0
    for p in Path(out_dir).rglob("*.png"):
        if p.name.startswith("latest"):
            continue
        try:
            if p.stat().st_mtime < cutoff:
                p.unlink()
                removed += 1
        except OSError:
            pass
    for d in sorted(Path(out_dir).rglob("*"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()
    if removed:
        log.info("pruned %d old frames", removed)


def timedelta_days(n):
    from datetime import timedelta
    return timedelta(days=n)


def clear_cache(work_dir):
    work_dir = Path(work_dir)
    if work_dir.exists():
        shutil.rmtree(work_dir, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default=str(config.OUTPUT_DIR))
    ap.add_argument("--work-dir", default=str(config.WORK_DIR))
    ap.add_argument("--now", help="override current UTC time, ISO format "
                                 "(for testing past windows)")
    args = ap.parse_args(argv)
    now = (datetime.fromisoformat(args.now).replace(tzinfo=timezone.utc)
           if args.now else datetime.now(timezone.utc))
    Path(args.work_dir).mkdir(parents=True, exist_ok=True)
    return run_cycle(Path(args.out_dir), Path(args.work_dir), now)


if __name__ == "__main__":
    sys.exit(main())
