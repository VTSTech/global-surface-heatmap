#!/usr/bin/env python3
"""Build surface_heatmap/assets/cities.json from GeoNames dumps.

Downloads (all free, CC-BY 4.0, https://download.geonames.org/export/dump/):
  cities500.zip          - cities with population >= 500 (~240k rows)
  admin1CodesASCII.txt   - admin-1 code -> name (state/province)
  countryInfo.txt        - country code -> name

Usage: place the three files in a directory and run
  python3 scripts/build_gazetteer.py <dir-with-dumps>
Output: surface_heatmap/assets/cities.json (~compact; fetched once by
the viewer for the cursor city/state/country readout).
"""

import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "surface_heatmap" / "assets" / "cities.json"


def main(dump_dir):
    dump_dir = Path(dump_dir)

    # country code -> name
    countries = {}
    for line in (dump_dir / "countryInfo.txt").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        countries[f[0]] = f[4]

    # "CC.ADMIN1" -> admin-1 name
    admin1 = {}
    for line in (dump_dir / "admin1CodesASCII.txt").read_text().splitlines():
        f = line.split("\t")
        if len(f) > 2:
            admin1[f[0]] = f[2]

    cities = []
    for line in (dump_dir / "cities500.txt").read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        if len(f) < 15:
            continue
        name, lat, lon, cc, a1 = f[1], f[4], f[5], f[8], f[10]
        try:
            lat10 = int(round(float(lat) * 100))
            lon10 = int(round(float(lon) * 100))
        except ValueError:
            continue
        state = admin1.get(f"{cc}.{a1}", "") if a1 else ""
        country = countries.get(cc, "")
        cities.append([name, state, country, lat10, lon10])

    data = {"source": "GeoNames (CC-BY 4.0), cities500",
            "countries": countries, "cities": cities}
    OUT.write_text(json.dumps(data, ensure_ascii=False,
                              separators=(",", ":")), encoding="utf-8")
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB, "
          f"{len(cities)} cities)")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
