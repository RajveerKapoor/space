"""Summarise the background test (lc2min_deep.py outputs in work/bkgtest/) into one table.

The in-transit change of SPOC's background estimate is dominated by scattered light, whose residuals about a local
quadratic are strongly time-correlated: even for TOI-700 d, 67% of transits show a |background change| > 2 sigma
of the white-noise error. The robust test therefore keeps only "quiet" transits (|background change| < 3 sigma, and
its error smaller than the SAP depth error, so that a large swing cannot pass through a large error) and
compares the dip in background-subtracted (SAP) and raw (SAP + background) flux there. A real transit has
raw ~ SAP > 0 in quiet transits; a dip made by background over-subtraction vanishes in raw flux.
Usage: python bkg_summary.py WORK_BKGTEST_DIR OUT_CSV"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd


def wm(x, e):
    w = 1 / e ** 2
    return float(np.sum(w * x) / w.sum()), float(1 / np.sqrt(w.sum()))


rows = []
for f in sorted(Path(sys.argv[1]).glob("*.json")):
    d = json.load(open(f)); r = d["rows"]
    prod = "TESS-SPOC FFI" if f.name.startswith("ffi_") else "SPOC 2-min"
    out = dict(tic=d["summary"]["tic"], period=d["summary"]["period"], product=prod, n_events=len(r))
    if r:
        g = {k: np.array([x[k] for x in r], float) for k in ("pdc", "sap", "raw", "bkg")}
        e = {k: np.array([x[k + "_err"] for x in r], float) for k in ("pdc", "sap", "raw", "bkg")}
        # quiet: background change consistent with zero AND measured well enough to matter (its error smaller
        # than the SAP depth error); otherwise a huge scattered-light swing passes as "quiet" through its huge error
        q = (np.abs(g["bkg"] / e["bkg"]) < 3) & (e["bkg"] < e["sap"])
        out["frac_bkg_gt2sig"] = round(float(np.mean(g["bkg"] / e["bkg"] > 2)), 2)
        out["frac_bkg_lt-2sig"] = round(float(np.mean(g["bkg"] / e["bkg"] < -2)), 2)
        for k in ("pdc", "sap", "raw"):
            m, s = wm(g[k], e[k]); out[k + "_all"] = f"{m:.0f}+-{s:.0f}"
        out["n_quiet"] = int(q.sum())
        if q.sum():
            for k in ("pdc", "sap", "raw", "bkg"):
                m, s = wm(g[k][q], e[k][q]); out[k + "_quiet"] = round(m); out[k + "_quiet_err"] = round(s)
            out["raw_quiet_snr"] = round(out["raw_quiet"] / out["raw_quiet_err"], 1)
    rows.append(out)
df = pd.DataFrame(rows).sort_values(["tic", "product"])
df.to_csv(sys.argv[2], index=False)
print(df.to_string(index=False))
