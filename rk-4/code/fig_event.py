"""Diagnostic figure for one event: AL residuals (after the 5-parameter source model) binned by scan, against the
lensing model along the physical direction; leave-one-scan-out theta_E; rotation null test.

usage: python fig_event.py source_id t0 u0 tE piEN piEE fs label out.png [loo.txt] [rot.txt]
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import common as C
import event_audit as E
import ulens as U


def main(sid, p, fs, label, out, loo_file=None, rot_file=None):
    ml = C.ml_table()
    a = U.load_astrometry(C.epoch_files()[sid])
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    row = ml.loc[sid]
    geo = U.Geometry(a["t"], ra, dec, row.t0par)
    e0 = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    tm, A = E.lens_template(a, geo, p, fs)
    X = E.design(a, [tm])
    c, cov, chi = E.wls(X, a["w"], e0)
    s = np.sqrt(max(1, chi / (len(a["w"]) - 6)))
    src = X[:, :5] @ c[:5]
    r = a["w"] - src
    g = U.scan_groups(a["t"])
    fig, ax = plt.subplots(1, 3 if loo_file else 1, figsize=(13 if loo_file else 6, 3.6))
    ax = np.atleast_1d(ax)
    yr = 2010 + a["t"] / 365.25
    ax[0].errorbar(yr, r, e0 * s, fmt=".", ms=3, color="0.5", lw=0.5, label="transits")
    for k in np.unique(g):
        m = g == k
        w = 1 / (e0[m] * s) ** 2
        ax[0].errorbar(yr[m].mean(), (w * r[m]).sum() / w.sum(), 1 / np.sqrt(w.sum()), fmt="o", ms=4, color="k")
    tt = np.linspace(a["t"].min(), a["t"].max(), 2000)
    order = np.argsort(a["t"])
    ax[0].plot(yr[order], c[5] * tm[order], "-", color="C3", lw=1.5,
               label=fr"$\theta_{{\rm E}}={c[5]:.2f}\pm{np.sqrt(cov[5,5])*s:.2f}$ mas")
    ax[0].axhline(0, color="0.7", lw=0.5)
    ax[0].set_xlabel("year")
    ax[0].set_ylabel("AL residual (mas)")
    ax[0].set_title(label, fontsize=9)
    ax[0].legend(fontsize=7, loc="best")
    if loo_file:
        L = np.loadtxt(loo_file)
        ax[1].errorbar(2010 + L[:, 3] / 365.25, L[:, 1], L[:, 2], fmt="o", ms=3, color="k")
        ax[1].axhline(c[5], color="C3")
        ax[1].axhline(0, color="0.7", lw=0.5)
        ax[1].set_xlabel("year of the omitted scan")
        ax[1].set_ylabel(r"$\theta_{\rm E}$ without that scan (mas)")
    if rot_file:
        z = np.loadtxt(rot_file)
        ax[2].plot(np.arange(0, 360, 10), z, "o-", color="k", ms=3)
        ax[2].axvline(0, color="C3")
        ax[2].axhline(0, color="0.7", lw=0.5)
        ax[2].set_xlabel(r"trajectory rotated by $\phi$ (deg)")
        ax[2].set_ylabel(r"$\theta_{\rm E}/\sigma$")
    fig.tight_layout()
    fig.savefig(out, dpi=150)


if __name__ == "__main__":
    v = sys.argv[1:]
    main(int(v[0]), [float(x) for x in v[1:6]], float(v[6]), v[7], v[8], *(v[9:11]))
