"""Predicted transit times (UTC) of the RK-3 habitable-zone candidates from their MCMC chains.

Each prediction propagates the joint (P, T0) posterior of the fit (code/fit.py), so the period-epoch correlation is
kept. TIC 30438054 is the exception: its in-sample fit wanders among period aliases, so its ephemeris comes from a
joint scan of all four QLP sectors including the 2025 out-of-sample ones (code/refine_ephemeris.py; 2026-12-03).

Usage: python ephemerides.py ../work/fit START_UTC END_UTC out.csv
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time

CANDS = [("GJ 3426", 252947361), ("LP 409-42", 306404119), ("TIC 30438054", 30438054), ("TIC 52176526", 52176526),
         ("TIC 219066321", 219066321), ("TIC 257023960", 257023960), ("TIC 4301086", 4301086),
         ("TIC 444060135", 444060135), ("TIC 198554292", 198554292)]


def samples(fitdir, tic):
    if tic == 30438054:
        # joint four-sector QLP posterior (S37, S64, S101, S102) from code/refine_ephemeris.py's grid scan,
        # with the chi-square differences halved to allow for red noise (noise scale 2)
        g = json.loads((Path(fitdir) / "tic30438054_ephem_grid.json").read_text())
        D = np.load(Path(fitdir) / "tic30438054_ephem_grid.npy")
        L = np.exp((D - D.max()) / 4.0).ravel(); L /= L.sum()
        PP, TT = np.meshgrid(np.array(g["Ps"]), g["Tref0"] + np.array(g["dTs"]), indexing="ij")
        idx = np.random.default_rng(2).choice(L.size, 20000, p=L)
        return PP.ravel()[idx], TT.ravel()[idx]
    res = json.loads((Path(fitdir) / f"tic{tic}_rho.json").read_text())
    ch = np.load(Path(fitdir) / f"tic{tic}_rho_chain.npy")
    tref = res["t0_btjd"][1] - np.median(ch[:, 1])
    return ch[:, 0], ch[:, 1] + tref


def main():
    fitdir, start, end, out = sys.argv[1:5]
    b0, b1 = Time(start).jd - 2457000, Time(end).jd - 2457000
    rows = []
    for name, tic in CANDS:
        P, T0 = samples(fitdir, tic)
        Pm, Tm = np.median(P), np.median(T0)
        n0, n1 = int(np.ceil((b0 - Tm) / Pm)), int(np.floor((b1 - Tm) / Pm))
        for n in range(n0, n1 + 1):
            t = T0 + n * P
            med = np.median(t); sig = 0.5 * np.diff(np.percentile(t, [15.87, 84.13]))[0]   # robust 1-sigma
            rows.append(dict(name=name, tic=tic, cycle=n, tmid_btjd=round(med, 4),
                             tmid_utc=Time(med + 2457000, format="jd").iso[:16], sigma_h=round(sig * 24, 2),
                             P=round(Pm, 6), T0_btjd=round(Tm, 4), sigma_P=float(0.5 * np.diff(np.percentile(P, [15.87, 84.13]))[0]), sigma_T0=float(0.5 * np.diff(np.percentile(T0, [15.87, 84.13]))[0])))
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    pd.set_option("display.width", 200)
    print(d.groupby("name").head(3)[["name", "tmid_utc", "sigma_h", "P", "T0_btjd"]].to_string(index=False))


if __name__ == "__main__":
    main()
