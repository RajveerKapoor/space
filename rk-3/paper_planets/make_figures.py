"""Figures for the RK-3 habitable-zone candidates paper.

Fig. 1: phase-folded TESS-SPOC 30-minute light curves of the nine habitable-zone "likely planets", with the median
        transit model and its 68% band from each candidate's MCMC chain (code/fit.py, TIC stellar-density prior).
Fig. 2: radius against insolation for the candidates and for known planets of stars cooler than 4,000 K
        (NASA Exoplanet Archive pscomppars), with the Kopparapu et al. (2014) habitable zone for a 3,200 K star.

Usage (from this directory): python make_figures.py ../work/shards ../work/fit ps_mdwarf.csv build/
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import batman
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "code"))
from vet import load                      # noqa: E402
from search import prepare, clean         # noqa: E402
from rk3lib import t14_central, mass_from_radius, hz_periods   # noqa: E402

G = 6.674e-8; DAY = 86400.0
plt.rcParams.update({"font.family": "serif", "font.size": 8.5, "axes.linewidth": 0.7,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True})

# name, TIC, folding ephemeris override (P, T0) or None
CANDS = [("GJ 3426", 252947361, None), ("LP 409-42", 306404119, None),
         ("TIC 30438054", 30438054, (7.389278, 2312.305384)),   # search period: the one recovered out of sample
         ("TIC 52176526", 52176526, None), ("TIC 219066321", 219066321, None), ("TIC 257023960", 257023960, None),
         ("TIC 4301086", 4301086, None), ("TIC 444060135", 444060135, None), ("TIC 198554292", 198554292, None)]


def model_lc(theta, tt):
    P, k, b, rho = theta
    a = (G * rho * 1.41 * P**2 * DAY**2 / (3 * np.pi)) ** (1 / 3)
    if b >= a:
        return np.ones_like(tt)
    p = batman.TransitParams()
    p.t0 = 0.0; p.per = P; p.rp = k; p.a = a; p.inc = np.degrees(np.arccos(b / a)); p.ecc = 0.0; p.w = 90.0
    p.limb_dark = "quadratic"; p.u = [0.25, 0.35]
    return batman.TransitModel(p, tt, supersample_factor=9, exp_time=1 / 48).light_curve(p)


def fig_lightcurves(shards, fitdir, out):
    fig, axes = plt.subplots(3, 3, figsize=(7.1, 6.4))
    summary = []
    for ax, (name, tic, eph) in zip(axes.flat, CANDS):
        rows = load(shards, tic); meta = rows[0]
        rad, teff = meta["radius"], meta["teff"]; mass = float(mass_from_radius(rad)); hz = hz_periods(teff, rad, mass)
        t, f, e, sec = prepare(rows)
        window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
        t, y, w, sec = clean(t, f, e, sec, window)
        res = json.loads((Path(fitdir) / f"tic{tic}_rho.json").read_text())
        ch = np.load(Path(fitdir) / f"tic{tic}_rho_chain.npy")
        P, T0 = (res["period"][1], res["t0_btjd"][1]) if eph is None else eph
        ph = (((t - T0 + P / 2) % P) - P / 2) * 24          # hours
        win = 6.0
        m = np.abs(ph) < win
        ph, yy, ww = ph[m], y[m], w[m]
        # 30-minute phase bins
        edges = np.arange(-win, win + 1e-9, 0.5); cen = 0.5 * (edges[1:] + edges[:-1])
        idx = np.digitize(ph, edges) - 1
        bm, be = np.full(cen.size, np.nan), np.full(cen.size, np.nan)
        for i in range(cen.size):
            s = idx == i
            if s.sum() >= 3:
                bm[i] = np.sum(yy[s] * ww[s]) / np.sum(ww[s]); be[i] = 1 / np.sqrt(np.sum(ww[s]))
        # model band from the chain (shape only, centred on zero)
        rng = np.random.default_rng(0); draws = ch[rng.choice(len(ch), 300, replace=False)]
        tm = np.linspace(-win, win, 400) / 24
        mods = np.array([model_lc((d[0], d[2], d[3], d[4]), tm) for d in draws]) - 1
        lo, med, hi = np.percentile(mods, [16, 50, 84], axis=0)
        ax.plot(ph, yy * 1e3, ".", ms=1.2, color="0.78", rasterized=True, zorder=1)
        ax.fill_between(tm * 24, lo * 1e3, hi * 1e3, color="C3", alpha=0.25, lw=0, zorder=2)
        ax.plot(tm * 24, med * 1e3, color="C3", lw=1.0, zorder=3)
        ax.errorbar(cen, bm * 1e3, be * 1e3, fmt="o", ms=2.4, color="k", lw=0.7, zorder=4)
        depth = -np.nanmin(med) * 1e3
        noise = np.nanmedian(be) * 1e3
        ax.set_ylim(-(1.7 * depth + 3 * noise), max(0.8 * depth, 4 * noise))
        ax.set_xlim(-win, win)
        rp = res["rp_rearth"]; S = res["insolation_searth"][1]
        ax.set_title(f"{name}", fontsize=8.5, pad=3)
        ax.text(0.03, 0.05, f"P = {P:.3f} d\n$R_p$ = {rp[1]:.2f}$^{{+{rp[2]-rp[1]:.2f}}}_{{-{rp[1]-rp[0]:.2f}}}\\,R_\\oplus$, S = {S:.2f}",
                transform=ax.transAxes, fontsize=7, va="bottom")
        summary.append(dict(name=name, tic=tic, P=P, T0=T0, rp=rp, S=S, depth_ppm=depth * 1e3, b=res["b"], k=res["rp_rs"]))
    for ax in axes[-1]:
        ax.set_xlabel("hours from mid-transit")
    for ax in axes[:, 0]:
        ax.set_ylabel("relative flux $-$ 1 (ppt)")
    fig.tight_layout(pad=0.4, h_pad=0.6, w_pad=0.5)
    fig.savefig(Path(out) / "fig_lightcurves.pdf", dpi=200)
    return summary


def seff(teff, kind):
    c = {"rv": (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15), "rg": (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
         "mg": (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16), "em": (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16)}[kind]
    T = teff - 5780.0
    return c[0] + c[1] * T + c[2] * T**2 + c[3] * T**3 + c[4] * T**4


LABEL_OFFSETS = {"GJ 3426": (4, -3), "LP 409-42": (4, -6), "TIC 30438054": (-4, -8), "TIC 52176526": (4, 3),
                 "TIC 219066321": (-3, 5), "TIC 257023960": (4, 0), "TIC 4301086": (-4, 2), "TIC 444060135": (4, 0),
                 "TIC 198554292": (4, 2)}


def fig_radius_insolation(summary, ps_csv, out):
    ps = pd.read_csv(ps_csv)
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    s = {k: seff(3200, k) for k in ("rv", "rg", "mg", "em")}
    ax.axvspan(s["em"], s["rv"], color="C2", alpha=0.10, lw=0)
    ax.axvspan(s["mg"], s["rg"], color="C2", alpha=0.16, lw=0)
    ax.scatter(ps.pl_insol, ps.pl_rade, s=5, color="0.65", lw=0, label="known planets, $T_{\\rm eff}<4000$ K")
    for d in summary:
        lo, me, hi = d["rp"]
        big = me > 3.5
        ax.errorbar(d["S"], me, yerr=[[me - lo], [hi - me]], fmt="o" if not big else "s", ms=3.5,
                    color="C3" if not big else "C1", lw=0.8, mfc="C3" if not big else "white", zorder=5)
        lab = d["name"].replace("TIC ", "")
        off = LABEL_OFFSETS.get(d["name"], (4, 2))
        ax.annotate(lab, (d["S"], me), xytext=off, textcoords="offset points", fontsize=5.6, color="0.15",
                    ha="right" if off[0] < 0 else "left")
    ax.scatter([1], [1], marker="$\\oplus$", s=60, color="C0", zorder=6)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(5, 0.12); ax.set_ylim(0.4, 16)
    from matplotlib.ticker import NullFormatter
    ax.xaxis.set_minor_formatter(NullFormatter()); ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("insolation $S$ ($S_\\oplus$)"); ax.set_ylabel("radius ($R_\\oplus$)")
    ax.set_xticks([0.2, 0.5, 1, 2, 4]); ax.set_xticklabels(["0.2", "0.5", "1", "2", "4"])
    ax.set_yticks([0.5, 1, 2, 4, 8, 16]); ax.set_yticklabels(["0.5", "1", "2", "4", "8", "16"])
    ax.text(0.53, 0.97, "habitable zone\n(3,200 K star)", transform=ax.transAxes, fontsize=6, color="C2", va="top", ha="center")
    ax.legend(loc="lower left", fontsize=6, frameon=False)
    fig.tight_layout(pad=0.3)
    fig.savefig(Path(out) / "fig_radius_insolation.pdf")


if __name__ == "__main__":
    shards, fitdir, ps_csv, out = sys.argv[1:5]
    Path(out).mkdir(parents=True, exist_ok=True)
    summ = fig_lightcurves(shards, fitdir, out)
    fig_radius_insolation(summ, ps_csv, out)
    pd.DataFrame(summ).to_csv(Path(out) / "summary.csv", index=False)
    for d in summ:
        print(d["name"], round(d["P"], 5), round(d["T0"], 4), [round(x, 2) for x in d["rp"]], round(d["S"], 2), round(d["depth_ppm"]))
