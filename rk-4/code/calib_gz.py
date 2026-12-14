"""Robustness check of the error calibration: k as a function of G AND of the catalogue's own significance.

The 90-degree-rotation statistic w (calib_errors.py) is insensitive to a real lens along the trajectory, so its scatter
may be studied in bins of the catalogued |theta_E / sigma| without circularity. Events whose catalogued significance is
inflated by correlated noise also show that noise perpendicular to the trajectory, so k rises with catalogued |z|.

usage: python3 calib_gz.py ../results/calib_errors_full.csv ../results/population_full.csv ../results/error_calibration_gz.json
"""
import json
import sys

import numpy as np
import pandas as pd

GB = [(0, 17), (17, 22)]
ZB = [(0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, 1e9)]


def rstd(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def main(cal_csv, pop_csv, out):
    c = pd.read_csv(cal_csv)
    p = pd.read_csv(pop_csv, usecols=["source_id", "gaia_thetaE", "gaia_thetaE_err"])
    c = c.merge(p.drop_duplicates("source_id"), on="source_id", how="left")
    c["zc"] = (c.gaia_thetaE / c.gaia_thetaE_err).abs().fillna(0)
    bins = []
    for glo, ghi in GB:
        for zlo, zhi in ZB:
            m = (c.g > glo) & (c.g <= ghi) & (c.zc >= zlo) & (c.zc < zhi) & c.w.notna()
            k = rstd(c.w[m])
            bins.append(dict(g_lo=glo, g_hi=ghi, zc_lo=zlo, zc_hi=zhi, n=int(m.sum()), k=round(float(k), 3)))
            print(f"G ({glo},{ghi}]  |z_cat| [{zlo},{zhi}): n={m.sum():4d}  k={k:.2f}")
    json.dump(dict(note="robustness check: k(G, catalogued |z|) from the 90-degree rotation residuals (calib_gz.py)",
                   bins=bins), open(out, "w"), indent=1)


def calib_k_gz(g, zc, path):
    zc = 0.0 if not np.isfinite(zc) else abs(zc)
    for b in json.load(open(path))["bins"]:
        if b["g_lo"] < g <= b["g_hi"] and b["zc_lo"] <= zc < b["zc_hi"]:
            return b["k"]
    return 1.0


if __name__ == "__main__":
    main(*sys.argv[1:4])
