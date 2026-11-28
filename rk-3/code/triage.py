"""End-to-end triage of all finished search shards.

1. rank.py: combine detections, label against known signals, apply screening cuts.
2. Keep detections on stars without a matching known signal (or alias of one).
3. vet_batch.py metrics (cached per tic/period).
4. Automatic flags and a final shortlist, one row per distinct signal.
Usage: python triage.py WORK_DIR"""
import sys, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

work = Path(sys.argv[1]); here = Path(__file__).parent; tri = work / "triage"
subprocess.run([sys.executable, str(here / "rank.py"), str(work / "det"), str(work / "known_signals.csv"), str(tri)], check=True)
s = pd.read_csv(tri / "screened.csv")
s = s[~s.known_class.isin(["known-signal", "known-signal-alias"])].copy()
s["key"] = s.tic.astype(str) + "_" + s.period.round(3).astype(str)
cache_f = tri / "vet_cache.csv"
cache = pd.read_csv(cache_f) if cache_f.exists() else pd.DataFrame(columns=["key"])
todo = s[~s.key.isin(cache.key)]
if len(todo):
    todo.to_csv(tri / "vet_todo.csv", index=False)
    subprocess.run([sys.executable, str(here / "vet_batch.py"), str(work / "shards"), str(tri / "vet_todo.csv"),
                    str(tri / "vet_new.csv")], check=True)
    new = pd.read_csv(tri / "vet_new.csv")
    cols = ["key"] + [c for c in new.columns if c not in s.columns]
    cache = pd.concat([cache, new[cols]], ignore_index=True).drop_duplicates("key", keep="last")
    cache.to_csv(cache_f, index=False)
v = s.merge(cache, on="key", how="left")
flags = {
    "flank_ok": v.flank_sigma.abs() < 3,
    "secondary_ok": v.sec_sigma_v.abs() < 3,
    "odd_even_ok": v.oe_sigma_v < 3,
    "both_halves": np.minimum(v.half_snr_a, v.half_snr_b) >= 3.5,
    "not_rotation_alias": ~v.rot_alias.astype(bool),
    "positive_local_depth": v.depth_local_ppm > 0,
    "nonedge_signal": (v.snr_nonedge >= 6) & (v.n_nonedge >= 3),
    "no_secondary_anywhere": v.sec_scan_sigma < 5,
    "survives_prewhitening": v.snr_prewhitened.isna() | (v.snr_prewhitened >= 0.75 * v.snr_box),
}
for k, f in flags.items():
    v[k] = f.fillna(False).astype(bool)
v["n_flags_failed"] = sum((~v[k]).astype(int) for k in flags)
v["auto_pass"] = v.n_flags_failed == 0
# one row per distinct signal per star (passes can repeat a signal)
v = v.sort_values("snr", ascending=False)
v["pgroup"] = (np.log(v.period) / 0.01).round()
v = v.drop_duplicates(subset=["tic", "pgroup"])
v.to_csv(tri / "vetted_all.csv", index=False)
fin = v[v.auto_pass].sort_values("snr", ascending=False)
fin.to_csv(tri / "shortlist.csv", index=False)
print(f"{len(v)} screened signals on stars without a matching known signal; {len(fin)} pass all automatic flags")
for k in flags:
    print(f"  {k:22s} fails {int((~v[k]).sum())}")
pd.set_option("display.width", 250)
print(fin[["tic", "pass_", "period", "snr", "depth_local_ppm", "duration_h", "n_tr", "rp_rearth", "insol", "tmag", "radius",
           "n_sectors", "known_class", "flank_sigma", "sec_sigma_v", "oe_sigma_v", "chi2_red", "half_snr_a", "half_snr_b",
           "prot", "prot_amp_ppm", "n_edge", "snr_nonedge", "sec_scan_sigma"]].round(2).to_string(index=False))
