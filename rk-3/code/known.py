"""Compile every previously reported TESS signal into one table.

Sources (downloaded November 2026):
  TOI list (ExoFOP), CTOI list (ExoFOP), NASA Exoplanet Archive pscomppars,
  all SPOC two-minute TCE tables on MAST (single- and multi-sector runs to S108),
  TESS-SPOC FFI DV download scripts (TIC IDs of FFI TCEs, Sectors 36+),
  TESS EB catalogue (Prsa et al. 2022) and duotransits (Hawthorn et al. 2024) via the
  nyu-planet-finders/reference-catalogs mirror.
Output: known_signals.csv with tic, source, label, period [d], epoch [BTJD], depth [ppm], duration [h].
"""
import re, sys
from pathlib import Path
import numpy as np
import pandas as pd

cat = Path(sys.argv[1]); out = Path(sys.argv[2])
rows = []

toi = pd.read_csv(cat / "toi.csv", comment="#")
rows.append(pd.DataFrame(dict(tic=toi["TIC ID"], source="TOI", label="TOI-" + toi["TOI"].astype(str),
            period=toi["Period (days)"], epoch=toi["Epoch (BJD)"] - 2457000, depth=toi["Depth (ppm)"],
            duration=toi["Duration (hours)"], disposition=toi["TFOPWG Disposition"].fillna("") + "/" + toi["TESS Disposition"].fillna(""))))

ctoi = pd.read_csv(cat / "ctoi.csv", comment="#")
rows.append(pd.DataFrame(dict(tic=ctoi["TIC ID"], source="CTOI", label="CTOI-" + ctoi["CTOI"].astype(str),
            period=ctoi["Period (days)"], epoch=ctoi["Transit Epoch (BJD)"] - 2457000, depth=ctoi["Depth ppm"],
            duration=ctoi["Duration (hrs)"], disposition=ctoi["User Disposition"].fillna(""))))

ps = pd.read_csv(cat / "ps.csv")
ps = ps[ps.tic_id.notna()]
rows.append(pd.DataFrame(dict(tic=ps.tic_id.str.replace("TIC ", "").astype(np.int64), source="PS", label=ps.pl_name,
            period=ps.pl_orbper, epoch=np.nan, depth=np.nan, duration=np.nan, disposition="confirmed")))

for f in sorted((cat / "tce").glob("*tcestats.csv")):
    t = pd.read_csv(f, comment="#", usecols=["tceid", "ticid", "tce_period", "tce_time0bt", "tce_depth", "tce_duration"])
    run = re.search(r"-(s\d{4}-s\d{4})_", f.name).group(1)
    rows.append(pd.DataFrame(dict(tic=t.ticid, source="SPOC-TCE", label=run + ":" + t.tceid.astype(str),
                period=t.tce_period, epoch=t.tce_time0bt, depth=t.tce_depth, duration=t.tce_duration, disposition="")))

ffi = []
for f in sorted((cat / "ffidv").glob("*.sh")):
    for m in re.finditer(r"tess_phot_(\d{16})-(s\d{4}-s\d{4})_tess_v1_dvr\.(?:pdf|xml)", f.read_text()):
        ffi.append((int(m.group(1)), m.group(2)))
ffi = pd.DataFrame(sorted(set(ffi)), columns=["tic", "run"])
rows.append(pd.DataFrame(dict(tic=ffi.tic, source="SPOC-FFI-TCE", label=ffi.run, period=np.nan, epoch=np.nan,
            depth=np.nan, duration=np.nan, disposition="")))

eb = pd.read_parquet(cat / "tess_eb_catalog_prsa2022.parquet")
rows.append(pd.DataFrame(dict(tic=eb.tic_id, source="TESS-EB", label="EB-" + eb.tic_id.astype(str) + "-" + eb.signal_id.astype(str),
            period=eb.period_d, epoch=eb.t0_btjd, depth=eb.primary_depth * 1e6, duration=eb.primary_duration_h,
            disposition="EB morph " + eb.morphology.astype(str))))
duo = pd.read_parquet(cat / "duotransits_hawthorn2024.parquet")
rows.append(pd.DataFrame(dict(tic=duo.tic_id, source="DUO-H24", label="Hawthorn24-" + duo.candidate_id.astype(str),
            period=duo.period_marg_d, epoch=duo.tc1_btjd, depth=duo.depth1_ppt * 1e3, duration=duo.duration_h,
            disposition="duotransit")))

k = pd.concat(rows, ignore_index=True)
k = k[k.tic.notna()]
k["tic"] = k.tic.astype(np.int64)
k.to_csv(out, index=False)
print(k.groupby("source").agg(rows=("tic", "size"), stars=("tic", "nunique")))
