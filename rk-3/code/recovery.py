"""Completeness on real planets: for every TOI (PC/CP/KP/APC) or confirmed planet on a searched star whose
period lies inside that star's searched range, report whether any search pass found it (period within 0.5%
of the known value or of P/2, P/3, 2P, 3P).
Usage: python recovery.py all_detections.csv known_signals.csv OUT.csv"""
import sys
import numpy as np
import pandas as pd

det = pd.read_csv(sys.argv[1]); known = pd.read_csv(sys.argv[2])
det = det[det.pass_ > 0]
rng = det.groupby("tic").agg(pmin=("pmin", "first"), pmax=("pmax", "first"), n_sectors=("n_sectors", "first"),
                             tmag=("tmag", "first"), radius=("radius", "first"))
k = known[known.source.isin(["TOI", "PS"]) & known.tic.isin(rng.index) & (known.period > 0)].copy()
k = k[~k.disposition.astype(str).str.contains("FP|FA")]
k = k.join(rng, on="tic")
k = k[(k.period >= k.pmin) & (k.period <= k.pmax)]
k = k.sort_values("source").drop_duplicates(subset=["tic", "period"]).copy()
ratios = np.array([1, 2, 3, 0.5, 1 / 3])
found, best_snr, pas = [], [], []
by = {t: g for t, g in det.groupby("tic")}
for _, r in k.iterrows():
    g = by[r.tic]
    rr = g.period.to_numpy()[:, None] / (r.period * ratios[None, :])
    hit = np.any(np.abs(rr - 1) < 0.005, axis=1)
    found.append(bool(hit.any())); best_snr.append(g.snr[hit].max() if hit.any() else np.nan)
    pas.append(int(g.pass_[hit].min()) if hit.any() else 0)
k["recovered"] = found; k["snr"] = best_snr; k["pass_found"] = pas
k.to_csv(sys.argv[3], index=False)
print(f"{len(k)} known planets/candidates inside searched ranges; recovered {k.recovered.sum()} ({k.recovered.mean():.0%})")
k["depth_bin"] = pd.cut(k.depth, [0, 1000, 3000, 10000, 1e6])
print(k.groupby("depth_bin", observed=True).recovered.agg(["size", "mean"]))
