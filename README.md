# cuba-geoint

Fire detections over Cuba from NOAA satellites, collected hourly into Parquet.

| Script | Satellite | Looks at Cuba | Pixel |
|---|---|---|---|
| `scan.py` | GOES-East (GOES-19, `ABI-L2-FDCC`) | every 5 minutes | over 2 km |
| `viirs.py` | NOAA-20 and NOAA-21 (VIIRS, `EFIRE`) | a few times a day, near 1:30 AM and PM | 375 m |

A GitHub Action runs both and commits new rows. A Cloudflare Worker (`trigger/`) starts it every hour.
Only metadata is stored; `source_key` names the NOAA file behind each row. Each run catches up from the last scan on record, so a late or skipped run leaves no gap.

- `data/detections/YYYY-MM-DD.parquet`: one row per fire pixel per scan, with position, province, confidence,
  fire radiative power (MW), temperature and area. Power, temperature and area are empty when NOAA gives none.
- `data/scans/YYYY-MM-DD.parquet`: one row per scan, fire or not, with the clear and cloudy share of the island.
  Use it to tell "no fire" from "cloud in the way" or "no data".

- `data/viirs_detections/YYYY-MM-DD.parquet`: one row per VIIRS fire pixel. `persistent_source` marks known steady
  heat, such as a gas flare.
- `data/viirs_granules/YYYY-MM-DD.parquet`: one row per VIIRS file checked, with `over_cuba` and the cloudy share.

Files are split by UTC day and all times are UTC.

    uv run scan.py                                              # catch up to now
    uv run scan.py --since 2026-12-01 --until 2026-12-02        # fill a past period

    duckdb -c "select * from 'data/detections/*.parquet' order by scan_start desc limit 20"

## Limits

- A detection is heat, not a cause. Farm burning, wildfire, industry and strikes can look the same.
- Positions are approximate (see pixel sizes above), and small or brief fires can be missed.
- Cloud hides fire. Fires at sea are not detected.
- This is not a safety or evacuation tool.

Province outlines: Natural Earth (public domain). Fire data: NOAA.
