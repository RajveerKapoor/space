"""Figures for the revised OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 paper (v2, 2026 December):
Gaia DR4 + our own KMTNet difference imaging (2015-2017), no OGLE data.

  fig_lightcurve_C : magnification vs time, Gaia (the two 2018 Oct 1 transits shown open) and KMTNet CTIO/SAAO/SSO
                     (daily bins), best parallax model; residuals below.
  fig_astrometry_C : Gaia along-scan positions after removing position, proper motion and parallax, split into the
                     two scan-angle families; the lensing shift for theta_E from all transits and without the two
                     excluded ones.
  fig_posterior_C  : theta_E with and without the two transits; lens-mass posterior (clean) with the luminous-lens limit.

usage: python make_figures_v2.py DIA_DIR CHAIN_PREFIX ASTRO_CSV OUTDIR [PYSIS_DIR]
"""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "blackhole"))
import dr4_ml_astro as A  # noqa: E402
import dr4_ml_fit as M  # noqa: E402
from dr4_ml_multi import Multi  # noqa: E402
from dr4_ml_ob150142_kmtdia import datasets, SID, T_SUSPECT  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.7, "xtick.direction": "in",
                     "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False})
COL = {"Gaia": "C3", "CTIO": "C0", "SAAO": "C2", "SSO": "C4"}


def colour(name):
    return next((v for k, v in COL.items() if k in name), "0.5")


def year(t):
    return Time(t + 2455197.5, format="jd").decimalyear


def daily(t, a, e):
    b = np.floor(t); out = []
    for k in np.unique(b):
        m = b == k; w = 1 / e[m] ** 2
        out.append((np.sum(t[m] * w) / w.sum(), np.sum(a[m] * w) / w.sum(), 1 / np.sqrt(w.sum())))
    return np.array(out)


def main(dia_dir, prefix, astro_csv, outdir, pysis_dir=None):
    os.makedirs(outdir, exist_ok=True)
    row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[SID]
    t0par = row.paczynski2_tmax
    ch = np.concatenate([np.load(f) for f in sorted(glob.glob(prefix + "_chain*.npy"))])
    tg, fg, eg = M.load(SID)
    sus = np.abs(tg - T_SUSPECT) < 1.0
    sets = datasets(dia_dir, pysis_dir)
    J = Multi(SID, sets, t0par)
    # best sample of the chain
    lp = [-0.5 * (J.resid(p) ** 2).sum() for p in ch[np.random.default_rng(1).choice(len(ch), 600, replace=False)]]
    pbest = ch[np.random.default_rng(1).choice(len(ch), 600, replace=False)][int(np.argmax(lp))]
    parts = J.parts(pbest)
    tt = np.linspace(-450, 1700, 4000) + 2050
    proto = M.Event(SID, tt, np.ones_like(tt), np.ones_like(tt), t0par, False)
    Amod = proto.mag(pbest)
    nopar = pbest.copy(); nopar[3:] = 0
    fig, (ax, ar) = plt.subplots(2, 1, figsize=(7.0, 4.6), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.1]))
    for (name, t, f, e, _), (Amp, fs, fb, r) in zip(sets, parts):
        a = (f - fb) / fs; ea = e / fs; mod = Amp
        if name == "Gaia":
            ax.errorbar(year(t), a, ea, fmt="o", ms=3.5, color=colour(name), lw=0.6, label="Gaia G", zorder=5)
            ar.errorbar(year(t), a - mod, ea, fmt="o", ms=3, color=colour(name), lw=0.6, zorder=5)
            fsus = fg[sus]
            ax.plot(year(tg[sus]), (fsus - fb) / fs, "o", mfc="none", mec="0.4", ms=5, zorder=6,
                    label="Gaia, 2018 Oct 1 (excluded)")
        else:
            b = daily(t, a, ea); bm = daily(t, mod, np.ones_like(mod))
            lab = name.replace("pySIS_", "KMTNet pySIS ").replace("KMT_", "KMTNet DIA ").replace("_", " ")
            ax.errorbar(year(b[:, 0]), b[:, 1], b[:, 2], fmt="." if "pySIS" in name else "s", ms=3 if "pySIS" in name else 2.5,
                        color=colour(name), lw=0.5, alpha=0.8, label=lab)
            ar.errorbar(year(b[:, 0]), b[:, 1] - bm[:, 1], b[:, 2], fmt=".", ms=2.5, color=colour(name), lw=0.4, alpha=0.7)
    ax.plot(year(tt), Amod, "k-", lw=1.0, label="parallax model", zorder=4)
    ax.axvspan(year(2015.82 * 0 + Time("2015-10-01").jd - 2455197.5), year(Time("2016-02-10").jd - 2455197.5),
               color="0.9", zorder=0)
    ax.text(year(Time("2015-12-01").jd - 2455197.5), 1.05, "not observable\n(solar conjunction)", ha="center",
            fontsize=7, color="0.4")
    ax.set_ylabel("magnification"); ax.set_ylim(0.85, 6.5); ax.legend(fontsize=7, ncol=2, loc="upper right")
    ar.axhline(0, color="k", lw=0.7); ar.set_ylim(-0.6, 0.6); ar.set_ylabel("residual")
    ar.set_xlabel("year"); ar.set_xlim(2015.0, 2018.9)
    fig.tight_layout(h_pad=0.2)
    fig.savefig(os.path.join(outdir, "fig_lightcurve_C.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "fig_lightcurve_C.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # astrometry
    tr = A.load_transits(astro_csv)
    e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
    sus_a = np.abs(tr.t.values - T_SUSPECT) < 1.0
    eprot = lambda t: M.Event(SID, t, np.ones_like(t), np.ones_like(t), t0par, False)
    best = None
    for conv in ((-1, 1), (-1, -1), (1, 1), (1, -1)):
        X = A.design(tr, A.shift_dir(tr, eprot, pbest, conv))
        c, cov, chi = A.wls(X[~sus_a], tr.w.values[~sus_a], e[~sus_a])
        ca, cova, chia = A.wls(X, tr.w.values, e)
        if best is None or chi < best[3]:
            best = (conv, c, cov, chi, ca, cova)
    conv, c, cov, _, ca, cova = best
    X = A.design(tr, A.shift_dir(tr, eprot, pbest, conv))
    lens_part = tr.w.values - X[:, :5] @ c[:5]
    psi = np.degrees(tr.psi.values) % 180
    fam = psi < 90
    fig, axs = plt.subplots(2, 1, figsize=(7.0, 4.8), sharex=True)
    for ax, sel, lab in ((axs[0], fam, r"$\psi$ mod 180$^\circ$ < 90$^\circ$"), (axs[1], ~fam, r"$\psi$ mod 180$^\circ$ > 90$^\circ$")):
        ok = sel & ~sus_a
        ax.errorbar(year(tr.t.values[ok]), lens_part[ok], e[ok], fmt="o", ms=3.5, color="C0", lw=0.6, label="Gaia transits")
        bad = sel & sus_a
        if bad.any():
            ax.errorbar(year(tr.t.values[bad]), lens_part[bad], e[bad], fmt="x", ms=6, color="0.45", lw=0.6,
                        label="2018 Oct 1 (excluded)")
        tdense = np.linspace(tr.t.values.min() - 30, tr.t.values.max() + 30, 600)
        dpsi = np.radians(np.median(psi[sel]))
        fake = pd.DataFrame(dict(t=tdense, psi=np.full(tdense.size, dpsi)))
        sd = A.shift_dir(fake, eprot, pbest, conv)
        ax.plot(year(tdense), c[5] * sd, "k-", lw=1, label=rf"$\theta_{{\rm E}}$ = {c[5]:.1f} mas (without them)")
        ax.plot(year(tdense), ca[5] * sd, "k--", lw=1, label=rf"$\theta_{{\rm E}}$ = {ca[5]:.1f} mas (all transits)")
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_ylabel("along-scan (mas)"); ax.text(0.01, 0.9, lab, transform=ax.transAxes, fontsize=8)
        ax.set_ylim(-5, 5)
    axs[0].legend(fontsize=7, loc="lower right", ncol=2)
    axs[1].set_xlabel("year")
    fig.tight_layout(h_pad=0.3)
    fig.savefig(os.path.join(outdir, "fig_astrometry_C.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "fig_astrometry_C.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    # posterior
    th_all, _, M_all = np.load(prefix + "_mass_all.npy")
    th_c, pi_c, M_c = np.load(prefix + "_mass_clean.npy")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    bins = np.linspace(-3, 7, 41)
    a1.hist(th_all, bins, histtype="step", color="0.5", ls="--", density=True, label="all transits")
    a1.hist(th_c, bins, histtype="step", color="k", density=True, label="without 2018 Oct 1")
    a1.axvline(0, color="0.7", lw=0.6)
    a1.set_xlabel(r"$\theta_{\rm E}$ (mas)"); a1.set_ylabel("posterior density"); a1.legend(fontsize=7)
    mb = np.linspace(0, 12, 31)
    for lo, hi, colr, lab in ((0, 1.4, "0.93", "WD"), (1.4, 3, "0.86", "NS"), (3, 12, "0.78", "BH")):
        a2.axvspan(lo, hi, color=colr, lw=0)
        a2.text((lo + min(hi, 7)) / 2, 0.92, lab, transform=a2.get_xaxis_transform(), ha="center", fontsize=7)
    a2.hist(M_c[M_c > 0], mb, histtype="step", color="k", density=True)
    a2.axvline(0.9, color="C3", lw=1, ls=":")
    a2.text(1.0, 0.55, "main-sequence\nlens excluded\nabove", transform=a2.get_xaxis_transform(), fontsize=6.5, color="C3")
    a2.set_xlabel(r"lens mass ($M_\odot$), $\theta_{\rm E}>0$ part"); a2.set_xlim(0, 10)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_posterior_C.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "fig_posterior_C.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("figures written; best trajectory", np.round(pbest, 5), "convention", conv,
          f"theta_E clean {c[5]:.2f}+-{np.sqrt(cov[5, 5]):.2f}, all {ca[5]:.2f}+-{np.sqrt(cova[5, 5]):.2f}")


if __name__ == "__main__":
    main(*sys.argv[1:6])
