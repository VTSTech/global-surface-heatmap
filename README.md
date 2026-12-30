# Global Surface Heatmap

Near-real-time global surface (skin) temperature heatmap built from the
10.3 µm infrared window channel of three geostationary weather satellites,
refreshed every 20 minutes. Runs unattended on a Raspberry Pi 5 (or any
small Linux box).

![sample frame](docs/sample.png)

Colors: yellow → orange → red = warm surface, blue → purple = cold cloud
tops, black = no coverage. In clear skies the value *is* the surface
temperature; clouds appear cold by nature of the IR window channel.

| Region | Satellite | Data access |
|---|---|---|
| Americas, Atlantic, E./W. Pacific | GOES-19 (East) + GOES-18 (West) | anonymous public S3 |
| E. Asia, Australia, W. Pacific | Himawari-9 (AHI) | anonymous public S3 |
| Europe, Africa, Indian Ocean | Meteosat-12 (FCI) | pending - free EUMETSAT account needed |

No API keys, no registration, no license fees - the satellite data comes
from NOAA's and JMA's public S3 buckets.

To keep the map one contiguous image, the gaps between the satellite
disks (Europe/Africa/Indian Ocean) and the polar caps are filled with
**GFS skin temperature** (NOAA's global model, anonymous download,
~350 KB/cycle, updated 4x/day). The fill is real data but an *estimate*:
it has no cloud detail and is feathered in under the satellite layers,
which always win where they have coverage. Set `GFS_FILL = False` in
`config.py` for satellite-only rendering.

The GFS fill needs the ecCodes C library: the `eccodes` PyPI package is
only the Python bindings, so `requirements.txt` pins `eccodeslib` too
(the wheel that actually carries the native library, for x64 and
Raspberry Pi aarch64 alike). If the library ever fails to import, the
pipeline logs it and continues without the fill - and the ☁ cloud
toggle hides itself, since the ground view can't be built.

## Quickstart (any Debian/Ubuntu box)

```bash
git clone https://github.com/VTSTech/global-surface-heatmap.git
cd surface-heatmap
./deploy/install.sh          # builds .venv, runs one cycle (~1-4 min)
cd output && python3 -m http.server 8090
# open http://localhost:8090
```

The first cycle downloads ~75 MB of satellite data and renders
`output/latest.png` plus an auto-refreshing `index.html`. Every further
cycle adds one frame to `output/YYYY/MM/DD/` and prunes frames older than
14 days.

To keep it rolling every 20 minutes without systemd, add a user crontab
entry (`crontab -e`):

```
6,26,46 * * * * cd /path/to/surface-heatmap && .venv/bin/python -m surface_heatmap >> heatmap.log 2>&1
```

## Raspberry Pi 5 (systemd)

Same as above for the install, then install the service units:

```bash
# edit User=/WorkingDirectory=/ExecStart= in both .service files first
sudo cp deploy/surface-heatmap.service deploy/surface-heatmap.timer \
        deploy/surface-heatmap-www.service /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now surface-heatmap.timer surface-heatmap-www.service
journalctl -u surface-heatmap -f     # watch cycles
```

The timer fires at :06/:26/:46 - by then, the satellite scans from the
slot ~5 minutes earlier have landed on AWS.

### SD card longevity (already designed for)

- all scratch work happens in `/dev/shm` (RAM) - the SD card only ever
  receives the final PNGs (~300 MB/day)
- install `zram-tools` (swap in RAM) and optionally `log2ram`
- 14 days of frames ≈ 4 GB of the 32 GB card

## Configuration

`surface_heatmap/config.py`:

| Setting | Default | Meaning |
|---|---|---|
| `GRID_RES_DEG` | 0.05 | output grid (~5.5 km). 0.1 halves RAM/CPU/file size |
| `KEEP_PNG_DAYS` | 14 | frame retention |
| `SCAN_LATENCY_MIN` | 5 | scan age required before fetch |
| `BT_MIN` / `BT_MAX` | 180 / 330 K | color scale range |
| `WORK_DIR` | /dev/shm/surface-heatmap | scratch (RAM-backed on the Pi) |

## The missing third: Meteosat-12

Europe/Africa/Indian Ocean coverage needs MTG FCI data from EUMETSAT
(free and open since 2025, but registration-required):

1. Register at <https://data.eumetsat.int/> and create an API token
2. `export EUMETSAT_TOKEN=...`
3. Implement `surface_heatmap/eumetsat.py` (the stub documents the
   recipe - it mirrors `himawari.py`)

Once the token is set, the pipeline calls the source automatically.

## How it works

Per cycle:

1. **Fetch** the newest band-13 (10.3 µm) full-disk scans: one netCDF per
   GOES + 10 HSD segments for Himawari (~75 MB total)
2. **Calibrate** counts → radiance → brightness temperature (Planck)
3. **Reproject** each geostationary disk onto a global 0.05°
   equirectangular grid (pyproj, nearest-neighbour, chunked)
4. **Blend** with cos(zenith) weighting - nadir views dominate, disk-edge
   pixels beyond zenith 78.4° are dropped
5. **Fill** gaps with GFS skin temperature (`gfs.py`: byte-range GRIB2
   record via the `.idx` file, decoded with eccodes, bias-guarded and
   feather-composited) - optional, `GFS_FILL = True`
6. **Render** a palette-quantized PNG (7200×3600, ~2-4 MB) with Natural
   Earth coastlines, country borders and province/state lines; update
   `latest.png` + `index.html`; prune

The `index.html` viewer is a Leaflet map over the single PNG: pan/zoom
(scroll or pinch), a cursor readout widget showing the temperature
(K / °C) and lat/lon wherever you point, a color legend, and it swaps in
the newest frame without losing your view position. The readout samples a
sidecar `latest_idx.png` that encodes the exact displayed value per pixel
(~0.6 K steps), so it is consistent with what you see.

A **cloud-layer toggle** switches between two views of the same moment:

- **☁ on** — what the satellite sees: surface in clear sky, thunderstorm
  tops (down to ~-90 °C) where clouds are opaque
- **☁ off** — cloud-free ground estimate: satellite where it agrees with
  the model (clear sky), GFS skin temperature where clouds block the
  surface

Measured on a x64 VM: ~65 s wall, ~1.5 GB peak RAM per cycle (with GFS
fill). A Pi 5 takes ~2-4 minutes - comfortably inside the 20-minute
window.

### Implementation notes

- `goes.py` uses the official ABI L1b Planck coefficients from the files;
  netCDF4 auto-applies `scale_factor`/`add_offset` (a double-application
  bug is how this project's GOES disk once ended up in the Indian Ocean)
- `himawari.py` is a minimal JMA HSD parser, validated pixel-by-pixel
  against satpy's `ahi_hsd` reader. HSD gotchas: everything is
  little-endian, calibration is block 5 (block 4 is navigation),
  `first_line_number_of_image_segment` is 1-based, and the line axis runs
  north→south with `y = (LOFF - row - 0.5) * step`
- GOES full-disk scans start at :x0 and end at :x9:52, landing on AWS
  ~2 minutes later; Himawari slots are named by start time. The frame
  timestamp is the newest contributing scan
- Himawari's sub-pixel navigation correction table (HSD block 8) is not
  applied - invisible at 5.5 km output
- An RTL-SDR *can* receive GOES HRIT directly (goestools) but adds
  nothing the S3 feed doesn't already provide here; this project uses
  the internet feed by design

## License & data credits

Code: MIT. Data courtesy of NOAA (GOES-R ABI) and JMA (Himawari-9 AHI).
Coastline, country-border and province/state overlays: Natural Earth
(public domain), bundled in `surface_heatmap/assets/`. City gazetteer
for the cursor readout: [GeoNames](https://www.geonames.org/) (CC-BY 4.0),
built from the `cities500` dump via `scripts/build_gazetteer.py`.
