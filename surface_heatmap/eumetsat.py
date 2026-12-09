"""Meteosat-12 (MTG-I1, FCI) source - STUB, NOT YET IMPLEMENTED.

Coverage: Europe, Africa, Middle East (~78W..78E) - the gap between the
GOES and Himawari disks. Filling it requires a free EUMETSAT Data Store
account; data is free and open (EUMETSAT open-data policy, 2025).

To enable once implemented:
  1. Register at https://data.eumetsat.int/ and create an API token
     (User Portal -> API key).
  2. export EUMETSAT_TOKEN=...  (and EUMETSAT_SECRET if required)
  3. Implement fetch_and_sample() mirroring himawari.py: FCI level-1c
     radiances for channel ir_105 (10.5 um, 2 km), radiance->BT via the
     file's calibration coefficients, geos projection at lon 0, then
     goes.sample_to_grid().

The Data Store REST API used to search/download products:
  https://data.eumetsat.int/docs/  (API reference under "Data Store")
"""

import logging

log = logging.getLogger(__name__)


def fetch_and_sample(sat_name, sat, now, lons, lats, cache_dir):
    log.warning("%s: Meteosat source not implemented yet - configure an "
                "EUMETSAT account and see surface_heatmap/eumetsat.py",
                sat_name)
    return None, None
