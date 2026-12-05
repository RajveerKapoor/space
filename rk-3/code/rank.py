"""Combine detections, label them against known signals and apply the screening cuts.
Usage: python rank.py DET_DIR KNOWN.csv OUT_DIR"""
import sys, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

det_dir, known, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
d = pd.concat([pd.read_csv(f) for f in sorted(det_dir.glob("shard*.csv")) if f.stat().st_size > 10], ignore_index=True)
d.to_csv(out / "all_detections.csv", index=False)
subprocess.run([sys.executable, str(Path(__file__).parent / "matchknown.py"), str(out / "all_detections.csv"), known,
                str(out / "all_detections_labelled.csv")], check=True)
d = pd.read_csv(out / "all_detections_labelled.csv")
cuts = {
    "snr>=7.3": d.snr >= 7.3,
    "n_transits>=3": d.n_transits >= 3,
    "no single transit dominates (max_single_frac<=0.5)": d.max_single_frac <= 0.5,
    "SNR without strongest transit >= 5": d.snr_without_max >= 5,
    "odd/even < 3 sigma": d.oe_sigma.fillna(0) < 3,
    "phase-0.5 box (dip or hump) < 3 sigma": d.sec_snr.fillna(0).abs() < 3,
    "depth < 3%": d.depth_ppm < 3e4,
}
m = np.ones(len(d), bool)
log = []
for k, v in cuts.items():
    m &= v.to_numpy(); log.append((k, int(m.sum()), int((m & (d.known_class == "new")).sum())))
for k, n, nn in log:
    print(f"{k:55s} {n:7d} pass  ({nn} on hosts with no known signal)")
d["pass_cuts"] = m
d.to_csv(out / "all_detections_labelled.csv", index=False)
c = d[m].sort_values("snr", ascending=False)
c.to_csv(out / "screened.csv", index=False)
print(c.known_class.value_counts())
