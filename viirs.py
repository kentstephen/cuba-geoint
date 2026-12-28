# /// script
# requires-python = ">=3.12"
# dependencies = ["h5py", "numpy", "pyarrow", "pyproj", "shapely"]
# ///
"""Collect VIIRS 375 m fire detections over Cuba into daily Parquet files.

NOAA-20 and NOAA-21 each pass over Cuba around 1:30 AM and 1:30 PM local time.
Sharper than GOES, but only a few looks a day. Like scan.py, each run catches up
from the last file on record.

  data/viirs_detections/YYYY-MM-DD.parquet  one row per fire pixel
  data/viirs_granules/YYYY-MM-DD.parquet    one row per 85-second file checked
"""
import argparse
import datetime as dt
import io
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pyarrow as pa

from scan import FIRST_RUN, RECHECK, ROOT, TS, UTC, Cuba, fetch, read_log, save

SATELLITES = {"NOAA-20": "n20", "NOAA-21": "n21"}
# UTC hours when either satellite can see Cuba. Files at other hours are never opened.
HOURS = {5, 6, 7, 8, 17, 18, 19, 20}
CONFIDENCE = {7: "low", 8: "nominal", 9: "high"}
PERSISTENT = {1: "oil_or_gas", 2: "volcano", 3: "solar_panel", 4: "urban", 5: "unclassified"}
CLOUD = 4

GRANULES = pa.schema([
    ("scan_start", TS), ("satellite", pa.string()), ("over_cuba", pa.bool_()), ("fire_pixels", pa.int32()),
    # Sample points sit about 24 km apart; a full view of Cuba holds roughly 200.
    ("sample_points", pa.int32()), ("cloud_fraction", pa.float32()), ("source_key", pa.string()),
])
DETECTIONS = pa.schema([
    ("scan_start", TS), ("satellite", pa.string()), ("latitude", pa.float64()), ("longitude", pa.float64()),
    ("province", pa.string()), ("confidence", pa.string()), ("frp_mw", pa.float32()),
    ("brightness_4um_k", pa.float32()), ("pixel_area_km2", pa.float32()), ("daytime", pa.bool_()),
    # Known steady heat, such as a gas flare. Empty for anything else.
    ("persistent_source", pa.string()),
    # Near the swath edge neighboring scan lines overlap, so one fire can appear twice.
    ("scan_overlap", pa.bool_()), ("source_key", pa.string()),
])


def bucket(satellite):
    return f"https://noaa-nesdis-{SATELLITES[satellite]}-pds.s3.amazonaws.com/"


def granule_time(key):
    return dt.datetime.strptime(re.search(r"_s(\d{14})", key)[1], "%Y%m%d%H%M%S").replace(tzinfo=UTC)


def list_granules(start, end):
    hour = start.replace(minute=0, second=0, microsecond=0)
    found = []
    while hour <= end:
        if hour.hour in HOURS:
            for satellite, code in SATELLITES.items():
                prefix = f"VIIRS_EFIRE_VIIRSI_EDR/{hour:%Y/%m/%d}/EFIRE-VIIRSI_v"
                # The version in the file name can change, so match the time after listing the day's version.
                for version in versions(satellite, prefix):
                    page = fetch(f"{bucket(satellite)}?list-type=2&prefix={prefix}{version}_{code}_s{hour:%Y%m%d%H}")
                    found += [(satellite, k) for k in re.findall(r"<Key>([^<]+\.nc)</Key>", page.decode())]
        hour += dt.timedelta(hours=1)
    return [(s, k) for s, k in found if start <= granule_time(k) <= end]


def versions(satellite, prefix, cache={}):
    if (satellite, prefix) not in cache:
        page = fetch(f"{bucket(satellite)}?list-type=2&delimiter=_&prefix={prefix}").decode()
        cache[satellite, prefix] = re.findall(r"EFIRE-VIIRSI_v([^_<]+)_</Prefix>", page)
    return cache[satellite, prefix]


def read_granule(satellite, key, cuba):
    with h5py.File(io.BytesIO(fetch(bucket(satellite) + key)), "r") as f:
        points = cuba.contains(f["Sampled_Longitude"][:], f["Sampled_Latitude"][:])
        sampled = f["Sampled_FireMask"][:][points]
        lon, lat = f["FP_Longitude"][:], f["FP_Latitude"][:]
        hit = np.where(cuba.contains(lon, lat))[0] if len(lon) else []
        start = granule_time(key)
        granule = dict(scan_start=start, satellite=satellite, over_cuba=bool(len(sampled) or len(hit)),
                       fire_pixels=len(hit), sample_points=len(sampled),
                       cloud_fraction=float((sampled == CLOUD).mean()) if len(sampled) else None, source_key=key)
        if not len(hit):
            return granule, []
        col = {n: f[f"FP_{n}"][:][hit] for n in ("FireMask", "FireRadiativePower", "BT4um", "PixelArea", "Day",
                                                 "PersistentAnomalyCategory", "Bowtie")}
        province = cuba.province(lon[hit], lat[hit])
    valid = lambda v: None if v == -9999 else float(v)
    rows = [dict(scan_start=start, satellite=satellite, latitude=round(float(lat[p]), 5),
                 longitude=round(float(lon[p]), 5), province=str(province[i]),
                 confidence=CONFIDENCE.get(int(col["FireMask"][i]), "unknown"),
                 frp_mw=valid(col["FireRadiativePower"][i]), brightness_4um_k=valid(col["BT4um"][i]),
                 pixel_area_km2=valid(col["PixelArea"][i]), daytime=bool(col["Day"][i] == 1),
                 persistent_source=PERSISTENT.get(int(col["PersistentAnomalyCategory"][i])),
                 scan_overlap=bool(col["Bowtie"][i] == 1), source_key=key) for i, p in enumerate(hit)]
    return granule, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--since", type=dt.datetime.fromisoformat, help="start of the period, UTC (default: last file on record)")
    ap.add_argument("--until", type=dt.datetime.fromisoformat, help="end of the period, UTC (default: now)")
    ap.add_argument("--data", type=Path, default=ROOT / "data")
    args = ap.parse_args()
    utc = lambda t: t.replace(tzinfo=UTC) if t.tzinfo is None else t.astimezone(UTC)

    done, last = read_log(args.data / "viirs_granules")
    end = utc(args.until) if args.until else dt.datetime.now(UTC)
    start = utc(args.since) if args.since else (last - RECHECK if last else end - FIRST_RUN)
    todo = [(s, k) for s, k in list_granules(start, end) if k not in done]
    if not todo:
        print("no new VIIRS files")
        # The longest normal wait between viewing windows is about 9 hours, plus delivery time.
        return 1 if last and not args.until and end - last > dt.timedelta(hours=15) else 0

    cuba = Cuba()

    def attempt(item):
        try:
            return read_granule(*item, cuba)
        except Exception as e:
            print(f"failed {item[1]}: {e!r}", file=sys.stderr)

    with ThreadPoolExecutor(12) as pool:
        results = [r for r in pool.map(attempt, todo) if r]
    granules = [g for g, _ in results]
    fires = [row for _, rows in results for row in rows]
    # Detections go first: if a run dies between the two, the file is not marked as done.
    seen, _ = read_log(args.data / "viirs_detections")
    save(args.data / "viirs_detections", [r for r in fires if r["source_key"] not in seen], DETECTIONS)
    save(args.data / "viirs_granules", granules, GRANULES)
    print(f"{len(granules)} VIIRS files checked, {len(todo) - len(granules)} failed, "
          f"{sum(g['over_cuba'] for g in granules)} over Cuba, {len(fires)} fire pixels")
    return 0 if len(granules) == len(todo) else 1


if __name__ == "__main__":
    sys.exit(main())
