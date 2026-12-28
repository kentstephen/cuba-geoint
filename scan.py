# /// script
# requires-python = ">=3.12"
# dependencies = ["h5py", "numpy", "pyarrow", "pyproj", "shapely"]
# ///
"""Collect GOES-East fire detections over Cuba into daily Parquet files.

Each run processes every 5-minute scan since the last one on record, so the
schedule can change, run late, or skip a slot without leaving a gap.

  data/detections/YYYY-MM-DD.parquet  one row per fire pixel per scan
  data/scans/YYYY-MM-DD.parquet       one row per scan, including scans with no fire
"""
import argparse
import datetime as dt
import io
import json
import re
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import shapely
from pyproj import Proj

ROOT = Path(__file__).parent
SATELLITE = "GOES-19"
BUCKET = "https://noaa-goes19.s3.amazonaws.com/"
PRODUCT = "ABI-L2-FDCC"
UTC = dt.timezone.utc
FIRST_RUN = dt.timedelta(hours=24)
# Scans can reach the bucket late, so each run looks back past the last one.
RECHECK = dt.timedelta(hours=3)
# About 2 km: keeps shoreline pixels whose center falls just off the coast.
COAST_BUFFER_DEG = 0.02
# Codes 30 to 35 are the same classes as 10 to 15, for a pixel that also
# had a fire in a recent earlier scan.
CLASSES = {0: "good", 1: "saturated", 2: "cloud_contaminated",
           3: "high_probability", 4: "medium_probability", 5: "low_probability"}
FIRE_CODES = [*range(10, 16), *range(30, 36)]

TS = pa.timestamp("s", tz="UTC")
SCANS = pa.schema([
    ("scan_start", TS), ("satellite", pa.string()), ("fire_pixels", pa.int32()),
    ("clear_fraction", pa.float32()), ("cloud_fraction", pa.float32()), ("source_key", pa.string()),
])
DETECTIONS = pa.schema([
    ("scan_start", TS), ("satellite", pa.string()), ("latitude", pa.float64()), ("longitude", pa.float64()),
    ("province", pa.string()), ("mask_code", pa.uint8()), ("confidence", pa.string()),
    ("seen_in_recent_scan", pa.bool_()), ("frp_mw", pa.float32()), ("fire_temp_k", pa.float32()),
    ("fire_area_m2", pa.float32()), ("source_key", pa.string()),
])


def fetch(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except OSError:
            if attempt == 2:
                raise


def scan_time(key):
    return dt.datetime.strptime(re.search(r"_s(\d{13})", key)[1], "%Y%j%H%M%S").replace(tzinfo=UTC)


def list_keys(start, end):
    hour = start.replace(minute=0, second=0, microsecond=0)
    keys = []
    while hour <= end:
        page = fetch(f"{BUCKET}?list-type=2&prefix={PRODUCT}/{hour:%Y/%j/%H}/").decode()
        keys += re.findall(r"<Key>([^<]+\.nc)</Key>", page)
        hour += dt.timedelta(hours=1)
    return sorted((k for k in keys if start <= scan_time(k) <= end), key=scan_time)


def scalar(attrs, name, default=None):
    return float(np.ravel(attrs[name])[0]) if name in attrs else default


def unpack(var, values):
    """Apply the unsigned flag, fill value, scale and offset."""
    kind = var.dtype
    if "true" in str(var.attrs.get("_Unsigned", "")).lower():
        kind = np.dtype(var.dtype.str.replace("i", "u"))
    raw = values.astype(kind)
    out = raw.astype("float64")
    if "_FillValue" in var.attrs:
        out[raw == np.ravel(var.attrs["_FillValue"]).astype(kind)[0]] = np.nan
    return out * scalar(var.attrs, "scale_factor", 1) + scalar(var.attrs, "add_offset", 0)


class Cuba:
    """Outline of Cuba (Guantanamo Bay included) and its provinces."""

    def __init__(self):
        features = json.loads((ROOT / "cuba.geojson").read_text())["features"]
        self.names = np.array([x["properties"]["name"] for x in features])
        shapes = np.array([shapely.from_geojson(json.dumps(x["geometry"])) for x in features])
        self.area = shapely.union_all(shapes).buffer(COAST_BUFFER_DEG)
        shapely.prepare(self.area)
        self.tree = shapely.STRtree(shapes)

    def contains(self, lon, lat):
        return shapely.contains_xy(self.area, lon, lat)

    def province(self, lon, lat):
        return self.names[self.tree.nearest(shapely.points(lon, lat))]


class Grid:
    """The fixed satellite grid, cut to the pixels that fall on Cuba."""

    def __init__(self, f, cuba):
        p = f["goes_imager_projection"].attrs
        height = scalar(p, "perspective_point_height")
        proj = Proj(proj="geos", sweep="x", h=height, lon_0=scalar(p, "longitude_of_projection_origin"),
                    a=scalar(p, "semi_major_axis"), b=scalar(p, "semi_minor_axis"))
        self.signature = self.sign(f)
        lon, lat = proj(*np.meshgrid(unpack(f["x"], f["x"][:]) * height, unpack(f["y"], f["y"][:]) * height),
                        inverse=True)
        west, south, east, north = cuba.area.bounds
        rows, cols = np.where((lon >= west) & (lon <= east) & (lat >= south) & (lat <= north))
        self.window = (slice(rows.min(), rows.max() + 1), slice(cols.min(), cols.max() + 1))
        lon, lat = lon[self.window], lat[self.window]
        self.inside = cuba.contains(lon, lat)
        self.lon, self.lat = lon[self.inside], lat[self.inside]
        self.province = cuba.province(self.lon, self.lat)

    @staticmethod
    def sign(f):
        return (f["Mask"].shape, scalar(f["goes_imager_projection"].attrs, "longitude_of_projection_origin"),
                *(scalar(f[a].attrs, "add_offset") for a in "xy"))


def read_scan(key, grid):
    with h5py.File(io.BytesIO(fetch(BUCKET + key)), "r") as f:
        if grid.sign(f) != grid.signature:
            raise ValueError("grid differs from the first scan in this run")
        mask = f["Mask"][grid.window][grid.inside].astype("uint8")
        hit = np.isin(mask, FIRE_CODES)
        start = scan_time(key)
        scan = dict(scan_start=start, satellite=SATELLITE, fire_pixels=int(hit.sum()),
                    clear_fraction=float((mask == 100).mean()),
                    cloud_fraction=float(((mask >= 200) & (mask <= 245)).mean()), source_key=key)
        if not hit.any():
            return scan, []
        power, temp, size = (unpack(f[n], f[n][grid.window][grid.inside][hit]) for n in ("Power", "Temp", "Area"))
    none = lambda v: None if np.isnan(v) else float(v)
    rows = [dict(scan_start=start, satellite=SATELLITE, latitude=round(float(la), 4), longitude=round(float(lo), 4),
                 province=str(pr), mask_code=int(m), confidence=CLASSES[int(m) % 10], seen_in_recent_scan=bool(m >= 30),
                 frp_mw=none(w), fire_temp_k=none(t), fire_area_m2=none(s), source_key=key)
            for la, lo, pr, m, w, t, s in zip(grid.lat[hit], grid.lon[hit], grid.province[hit], mask[hit],
                                              power, temp, size)]
    return scan, rows


def save(folder, rows, schema):
    """Merge rows into the file for each UTC day."""
    days = {}
    for r in rows:
        days.setdefault(r["scan_start"].date(), []).append(r)
    for day, new in days.items():
        path = folder / f"{day}.parquet"
        table = pa.Table.from_pylist(new, schema=schema)
        if path.exists():
            table = pa.concat_tables([pq.read_table(path, schema=schema), table])
        table = table.sort_by([(c, "ascending") for c in ("scan_start", "latitude", "longitude") if c in schema.names])
        folder.mkdir(parents=True, exist_ok=True)
        temp = path.with_suffix(".tmp")
        pq.write_table(table, temp, compression="zstd")
        temp.replace(path)


def read_log(folder):
    """Source files already on record in a folder, and the time of the newest."""
    keys, last = set(), None
    for path in sorted(folder.glob("*.parquet")):
        log = pq.read_table(path, columns=["source_key", "scan_start"])
        keys.update(log["source_key"].to_pylist())
        last = max(log["scan_start"].to_pylist())
    return keys, last


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--since", type=dt.datetime.fromisoformat, help="start of the period, UTC (default: last scan on record)")
    ap.add_argument("--until", type=dt.datetime.fromisoformat, help="end of the period, UTC (default: now)")
    ap.add_argument("--data", type=Path, default=ROOT / "data")
    args = ap.parse_args()
    utc = lambda t: t.replace(tzinfo=UTC) if t.tzinfo is None else t.astimezone(UTC)

    done, last = read_log(args.data / "scans")
    end = utc(args.until) if args.until else dt.datetime.now(UTC)
    start = utc(args.since) if args.since else (last - RECHECK if last else end - FIRST_RUN)

    keys = [k for k in list_keys(start, end) if k not in done]
    if not keys:
        print("no new scans")
        # The satellite scans every 5 minutes, so a long silence is a fault, not a quiet day.
        return 1 if last and not args.until and end - last > RECHECK else 0

    with h5py.File(io.BytesIO(fetch(BUCKET + keys[-1])), "r") as f:
        grid = Grid(f, Cuba())

    def attempt(key):
        try:
            return read_scan(key, grid)
        except Exception as e:
            print(f"failed {key}: {e!r}", file=sys.stderr)

    with ThreadPoolExecutor(12) as pool:
        results = [r for r in pool.map(attempt, keys) if r]
    scans = [s for s, _ in results]
    fires = [row for _, rows in results for row in rows]
    # Detections go first: if a run dies between the two, the scan is not marked as done.
    seen, _ = read_log(args.data / "detections")
    save(args.data / "detections", [r for r in fires if r["source_key"] not in seen], DETECTIONS)
    save(args.data / "scans", scans, SCANS)
    print(f"{len(scans)} scans added, {len(keys) - len(scans)} failed, "
          f"{len(fires)} fire pixels in {sum(s['fire_pixels'] > 0 for s in scans)} scans")
    return 0 if len(scans) == len(keys) else 1


if __name__ == "__main__":
    sys.exit(main())
