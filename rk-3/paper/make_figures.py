"""Figures and numbers for the OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 paper.

version A: Gaia DR4 + OGLE EWS + KMTNet (chain from blackhole/dr4_ml_ob150142.py, BLEND_FLOOR=0.5)
version B: Gaia DR4 + KMTNet only      (chain from blackhole/dr4_ml_multi.py,    BLEND_FLOOR=0.5)

usage: python make_figures.py A|B chain.npy ogle_phot.dat kmt_dir epoch_astrometry.csv outdir
Writes fig_lightcurve_<v>.pdf, fig_posterior_<v>.pdf, fig_astrometry_<v>.pdf and numbers_<v>.txt.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "blackhole"))
import dr4_ml_astro as A  # noqa: E402
import dr4_ml_fit as M  # noqa: E402
import dr4_ml_multi as MM  # noqa: E402
from dr4_light_test import ms_MG  # noqa: E402

SID = 4042386316815947648
MM.BLEND_FLOOR = 0.5
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.7, "xtick.direction": "in",
                     "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False})


def year(t):
    return Time(t + 2455197.5, format="jd").decimalyear


def main(version, chain_npy, ogle_file, kmt_dir, astro_csv, outdir):
    os.makedirs(outdir, exist_ok=True)
    row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[SID]
    t0par = row.paczynski2_tmax
    sets = []
    if version == "A":
        o = np.loadtxt(ogle_file)
        fo = 10 ** (-0.4 * (o[:, 1] - 18))
        sets.append(("OGLE $I$", o[:, 0] - 2455197.5, fo, fo * o[:, 2] * np.log(10) / 2.5, True))
    tg, fg, eg = M.load(SID)
    sets.append(("Gaia $G$", tg, fg, eg, True))
    for site, lab in (("KMTC22_I", "KMTC $I$"), ("KMTS22_I", "KMTS $I$"), ("KMTA22_I", "KMTA $I$")):
        k = MM.load_kmt(os.path.join(kmt_dir, site + ".pysis"))
        sets.append((lab, *k, False))
    J = MM.Multi(SID, sets, t0par)
    ch = np.load(chain_npy)
    med = np.median(ch, axis=0)
    best = least_squares(J.resid, med, bounds=([t0par - 300, -3, -1, -3, -3], [t0par + 300, 3, 8, 3, 3]))
    parts = J.parts(best.x)
    scales = [np.sqrt((p[3] ** 2).sum() / max(1, len(p[3]) - 4)) for p in parts]
    chi_par = sum((p[3] ** 2).sum() / s ** 2 for p, s in zip(parts, scales))
    # no-parallax comparison fit (pi_E fixed at 0), same error scaling
    Jn = MM.Multi(SID, [(s[0], s[1], s[2], s[3] * k, s[4]) for s, k in zip(sets, scales)], t0par)
    r0 = least_squares(lambda q: Jn.resid([q[0], q[1], q[2], 0.0, 0.0]), best.x[:3],
                       bounds=([t0par - 300, -3, -1], [t0par + 300, 3, 8]))
    chi_nopar = 2 * r0.cost
    p_nopar = [r0.x[0], r0.x[1], r0.x[2], 0.0, 0.0]
    lines = [f"version {version}: datasets " + ", ".join(f"{s[0]} {len(s[1])}" for s in sets),
             f"error scales {np.round(scales, 2)}",
             f"best fit: t0 = {best.x[0]:.2f} (Gaia days) = {Time(best.x[0]+2455197.5, format='jd').iso[:10]}, "
             f"u0 = {best.x[1]:.4f}, tE = {np.exp(best.x[2]):.1f}, piE = ({best.x[3]:.4f}, {best.x[4]:.4f})",
             f"chi2 (rescaled errors): parallax {chi_par:.1f}, no parallax {chi_nopar:.1f}, "
             f"delta chi2 = {chi_nopar - chi_par:.1f} for 2 extra parameters"]
    q = lambda x: "{:.3f} ({:.3f}-{:.3f}) [2.3-97.7%: {:.3f}-{:.3f}]".format(
        *np.percentile(x, [50, 16, 84, 2.3, 97.7]))
    piE = np.hypot(ch[:, 3], ch[:, 4])
    lines += [f"tE {q(np.exp(ch[:,2]))}", f"u0 {q(ch[:,1])}", f"t0 {q(ch[:,0])}", f"piE_N {q(ch[:,3])}",
              f"piE_E {q(ch[:,4])}", f"|piE| {q(piE)}"]
    rng = np.random.default_rng(42)
    # blend fractions in the calibrated sets
    idx = rng.choice(len(ch), 600, replace=False)
    fb_frac = {s[0]: [] for s in sets if s[4]}
    for k in idx:
        pp = J.parts(ch[k])
        for s, p in zip(sets, pp):
            if s[4]:
                fb_frac[s[0]].append(p[2] / (p[1] + p[2]))
    for kk, v in fb_frac.items():
        lines.append(f"blend fraction of baseline flux, {kk}: {q(np.array(v))}")
    # theta_E: Gaia Level 3 and own refit of the epoch astrometry (both perpendicular conventions)
    tr = A.load_transits(astro_csv)
    e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
    proto = lambda t: M.Event(SID, t, np.ones_like(t), np.ones_like(t), t0par, False)
    th_own, pi_own, dchi = [], [], []
    for conv in ((-1, 1), (-1, -1)):
        for k in rng.choice(len(ch), 2000, replace=False):
            X = A.design(tr, A.shift_dir(tr, proto, ch[k], conv))
            c, cov, chi = A.wls(X, tr.w.values, e)
            c0, _, chi0 = A.wls(A.design(tr), tr.w.values, e)
            th_own.append(rng.normal(c[5], np.sqrt(cov[5, 5]) * np.sqrt(max(1.0, chi / (len(tr) - 6)))))
            pi_own.append(piE[k])
            dchi.append(chi0 - chi)
    th_own, pi_own = np.array(th_own), np.array(pi_own)
    th_g = np.clip(rng.normal(row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, len(piE)), 1e-3, None)
    Mg = th_g / (8.144 * piE)
    Mo = np.where(th_own > 0, th_own / (8.144 * pi_own), 0)
    lines += [f"astrometry: {len(tr)} transits; lensing term improves chi2 by {np.median(dchi):.1f} (median over trajectories)",
              f"theta_E own {q(th_own)}  P(theta_E>0) = {np.mean(th_own>0):.3f}",
              f"theta_E Gaia L3 = {row.paczynski3_einstein_radius:.3f} +- {row.paczynski3_einstein_radius_error:.3f}",
              f"M (Gaia theta_E) {q(Mg)}  P(M>3) = {np.mean(Mg>3):.3f}  P(M>1.4) = {np.mean(Mg>1.4):.3f}",
              f"M (own theta_E)  {q(Mo)}  P(M>3) = {np.mean(Mo>3):.3f}  P(M>1.4) = {np.mean(Mo>1.4):.3f}"]
    # lens distance and dark-lens test (source in the bulge, parallax 0.12 +- 0.03 mas)
    for lab, th, pi, Mm in (("Gaia", th_g, piE, Mg), ("own", th_own, pi_own, Mo)):
        ok = th > 0
        plxS = np.clip(rng.normal(0.12, 0.03, ok.sum()), 0.04, None)
        plxL = th[ok] * pi[ok] + plxS
        DL = 1 / plxL
        lines.append(f"D_L ({lab} theta_E) kpc {q(DL)}; mu_rel = theta_E/tE mas/yr "
                     f"{q(th[ok] / (np.exp(rng.choice(ch[:,2], ok.sum()))/365.25))}")
        AG = rng.uniform(0.6, 1.7, ok.sum())  # G-band extinction to the lens (A_I = 0.90 to the source field)
        Glens = ms_MG(np.clip(Mm[ok], 0.1, 30)) + 5 * np.log10(DL * 100) + AG
        Gbase = row.paczynski1_g0
        fr = 10 ** (-0.4 * (Glens - Gbase))
        lim = np.percentile(fb_frac["Gaia $G$"], 97.7)
        heavy = Mm[ok] > 1.4
        lines.append(f"dark-lens test ({lab}): Gaia blend limit (97.7%) {lim:.3f} of baseline; "
                     f"fraction of M>1.4 samples whose MS lens would exceed it: {np.mean(fr[heavy]/(1+fr[heavy]) > lim):.3f}; "
                     f"median lens G if MS: {np.median(Glens[heavy]):.1f} vs baseline G {Gbase:.2f}")
    open(os.path.join(outdir, f"numbers_{version}.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

    # ---------- Figure 1: light curve ----------
    cols = {"OGLE $I$": "#7a7a7a", "Gaia $G$": "#c0392b", "KMTC $I$": "#1f77b4", "KMTS $I$": "#2ca02c",
            "KMTA $I$": "#9467bd"}
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(6.8, 4.6), sharex=True, gridspec_kw=dict(height_ratios=[3, 1], hspace=0))
    tm = np.linspace(1500, 3000, 3000)
    evm = M.Event(SID, tm, np.ones_like(tm), np.ones_like(tm), t0par, False)
    Abest, Anop = evm.mag(best.x), evm.mag(p_nopar)
    for (lab, t, f, ef, cb), p, s in zip(sets, parts, scales):
        Amp, fs, fb, _ = p
        Aobs, eA = (f - fb) / fs, ef * s / fs
        res = Aobs - Amp
        if lab.startswith("KMT") or lab.startswith("OGLE"):
            nb = np.floor(t).astype(int)
            df = pd.DataFrame(dict(b=nb, t=t, A=Aobs, w=1 / eA ** 2, r=res))
            g = df.groupby("b").apply(lambda x: pd.Series(dict(t=np.average(x.t, weights=x.w), A=np.average(x.A, weights=x.w),
                                                               r=np.average(x.r, weights=x.w), e=1 / np.sqrt(x.w.sum()))),
                                      include_groups=False)
            t, Aobs, eA, res = g.t.values, g.A.values, g.e.values, g.r.values
        ms = 3.2 if lab.startswith("Gaia") else 1.6
        ax.errorbar(year(t), Aobs, eA, fmt="o", ms=ms, lw=0.5, color=cols[lab], label=lab, zorder=3 if lab.startswith("Gaia") else 2)
        axr.errorbar(year(t), res, eA, fmt="o", ms=ms, lw=0.5, color=cols[lab])
    ax.plot(year(tm), Abest, "k-", lw=1.0, label="parallax model", zorder=4)
    ax.plot(year(tm), Anop, "k--", lw=0.8, label="no-parallax model", zorder=4)
    axr.plot(year(tm), Anop - Abest, "k--", lw=0.8)
    axr.axhline(0, color="k", lw=0.6)
    ax.set_ylabel("magnification $A$")
    axr.set_ylabel("$A_{\\rm obs}-A_{\\rm model}$")
    axr.set_xlabel("year")
    ax.set_xlim(2014.2, 2017.9)
    ax.set_ylim(0.6, 13.5)
    axr.set_ylim(-1.2, 1.2)
    ax.legend(ncol=2, fontsize=7.5, loc="upper left")
    fig.savefig(os.path.join(outdir, f"fig_lightcurve_{version}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, f"fig_lightcurve_{version}.png"), dpi=170, bbox_inches="tight")
    plt.close(fig)

    # ---------- Figure 2: pi_E and mass posteriors ----------
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.8, 2.8))
    sub = ch[rng.choice(len(ch), min(4000, len(ch)), replace=False)]
    a1.plot(sub[:, 4], sub[:, 3], ".", ms=1, color="#34495e", alpha=0.35)
    a1.axhline(0, color="0.6", lw=0.5)
    a1.axvline(0, color="0.6", lw=0.5)
    a1.set_xlabel("$\\pi_{{\\rm E},E}$")
    a1.set_ylabel("$\\pi_{{\\rm E},N}$")
    lim = max(0.12, 1.3 * np.percentile(piE, 99))
    a1.set_xlim(-lim, lim)
    a1.set_ylim(-lim, lim)
    a1.set_aspect("equal")
    bins = np.linspace(0, 16, 65)
    a2.axvspan(0, 1.4, color="#f4d03f", alpha=0.25, lw=0)
    a2.axvspan(1.4, 3.0, color="#85c1e9", alpha=0.25, lw=0)
    a2.axvspan(3.0, 16, color="#7f8c8d", alpha=0.18, lw=0)
    a2.hist(np.clip(Mg, 0, 15.99), bins, density=True, histtype="step", color="k", lw=1.1, label="Gaia L3 $\\theta_{\\rm E}$")
    a2.hist(np.clip(Mo[Mo > 0], 0, 15.99), bins, density=True, histtype="step", color="#c0392b", lw=1.1,
            label="this work, $\\theta_{\\rm E}$ refit")
    for x, s in ((0.7, "WD"), (2.2, "NS"), (9.5, "BH")):
        a2.text(x, a2.get_ylim()[1] * 0.92, s, ha="center", fontsize=8, color="0.25")
    a2.set_xlabel("lens mass $M_{\\rm L}$ ($M_\\odot$)")
    a2.set_ylabel("posterior density")
    a2.set_xlim(0, 16)
    a2.legend(fontsize=7.5, loc="upper right", bbox_to_anchor=(1.0, 0.86))
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"fig_posterior_{version}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, f"fig_posterior_{version}.png"), dpi=170, bbox_inches="tight")
    plt.close(fig)

    # ---------- Figure 3: astrometric microlensing signal ----------
    conv = (-1, -1)
    X = A.design(tr, A.shift_dir(tr, proto, best.x, conv))
    c, cov, chi = A.wls(X, tr.w.values, e)
    resid5 = tr.w.values - X[:, :5] @ c[:5]
    model = c[5] * X[:, 5]
    tt = np.linspace(tr.t.min(), tr.t.max(), 2000)
    fig, ax = plt.subplots(figsize=(6.8, 2.4))
    ax.errorbar(year(tr.t.values), resid5, e, fmt="o", ms=3, lw=0.5, color="#34495e", label="Gaia AL residual, 5-parameter fit (per transit)")
    ax.plot(year(tr.t.values), model, "s", ms=3.5, mfc="none", mec="#c0392b",
            label=f"lensing shift, $\\theta_{{\\rm E}}$ = {c[5]:.2f} mas")
    evt = M.Event(SID, tt, np.ones_like(tt), np.ones_like(tt), t0par, False)
    ax.axvline(year(best.x[0]), color="0.5", lw=0.6, ls=":")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("year")
    ax.set_ylabel("along-scan offset (mas)")
    ax.legend(fontsize=7.5, loc="upper left", ncol=2)
    ax.set_ylim(-3.8, 5.2)
    fig.savefig(os.path.join(outdir, f"fig_astrometry_{version}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(outdir, f"fig_astrometry_{version}.png"), dpi=170, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main(*sys.argv[1:7])
