"""Peaks from the USGS STN ocean-side sensor files on Hatteras (Hannah 2026-12-09).

Reads every file in data/raw/storm_observations/usgs_stn_sensors/<year>_<storm>_<site>_<STN instrument id>/ (downloaded
2026-12-09 from api.waterdata.usgs.gov/stnservices/files/<id>/download/) and writes one row per sensor:
  - peak of the unfiltered series (wave crests included), when the file has one
  - peak of the storm-tide series (waves filtered out)
  - the sensor's dry reading (lowest value; a dry pressure sensor reads its own elevation) and the share of
    samples at that dry level, so dry-biased storm tides can be flagged.
All levels ft NAVD88 in the files, converted to m. Run with python -I (files are downloaded data).
Output: 2-water-levels/5-high-water-marks/tables/stn_sensor_peaks.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(
    r"D:/research/UNC/ch1_hatteras/data/raw/storm_observations/usgs_stn_sensors")
FT = 0.3048


def read(p):
    if p.suffix == ".txt":   # Irene 2011 storm-tide mapper format
        hdr = next(i for i, l in enumerate(open(p, encoding="latin-1")) if l.startswith("date_time"))
        t = pd.read_csv(p, sep="\t", skiprows=hdr).dropna(subset=["elevation"])
        return pd.to_datetime(t.iloc[:, 0]), None, t["elevation"].astype(float), "UTC"
    if p.suffix == ".nc":
        import xarray as xr
        x = xr.open_dataset(p)
        v = {k.lower(): k for k in x.data_vars}
        unf = next((x[v[k]] for k in v if "unfiltered" in k), None)
        st = next((x[v[k]] for k in v if "storm" in k or k == "wl"), None)
        tt = pd.to_datetime(x["time"].values)
        return tt, (None if unf is None else pd.Series(unf.values)), pd.Series(st.values), "UTC"
    t = pd.read_csv(p, skiprows=1, index_col=0, low_memory=False)
    cols = {c.lower(): c for c in t.columns}
    unf = next((t[cols[c]] for c in cols if c.startswith("unfiltered")), None)
    st = next(t[cols[c]] for c in cols if c.startswith("storm tide"))
    tcol = next(cols[c] for c in cols if "time" in c)
    return pd.to_datetime(t[tcol], format="%m/%d/%y %H:%M:%S"), unf, st, tcol


rows = []
for f in sorted(D.glob("*/*")):
    if f.suffix not in (".csv", ".txt", ".nc") or f.parent.name.startswith("_"):
        continue
    yr, storm, site, sid = f.parent.name.split("_")
    tt, unf, st, tz = read(f)
    st = st.astype(float).reset_index(drop=True)
    ref = unf.astype(float).reset_index(drop=True) if unf is not None else st
    dry = float(np.nanmin(ref))
    dry_share = float(np.mean(ref < dry + 0.1))   # within 0.1 ft of the dry reading
    r = dict(storm=f"{storm} {yr}", site=site, stn_id=int(sid), file=f.name, time_zone=tz,
             peak_stormtide_m=round(float(np.nanmax(st)) * FT, 3),
             time_stormtide=tt.iloc[int(np.nanargmax(st.values))],
             dry_reading_m=round(dry * FT, 3), share_dry=round(dry_share, 3))
    if unf is not None:
        u = unf.astype(float).reset_index(drop=True)
        r.update(peak_unfiltered_m=round(float(np.nanmax(u)) * FT, 3), time_unfiltered=tt.iloc[int(np.nanargmax(u.values))])
    rows.append(r)
    print(r, flush=True)

out = Path(r"D:/research/UNC/ch1_hatteras/model_runs/output/raw_runs/experiments/2026-12-08-base-committee-questions/2-water-levels/5-high-water-marks/tables/stn_sensor_peaks.csv")
pd.DataFrame(rows).to_csv(out, index=False)
print(out)
