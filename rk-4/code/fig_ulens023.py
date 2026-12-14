"""Figure for GaiaDR3-ULENS-023 (Gaia DR4 6059816980526317568): G/BP/RP light curve with the blended parallax model,
the rotation (direction) test, and the lens-mass posterior.

usage: python fig_ulens023.py out.pdf
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

import candidate_audit as CA
import common as C
import event_audit as E
import fig_candidates as FC
import joint_fit as J
import ulens as U

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SID = 6059816980526317568
INK, ACC, GREY, BLUE = FC.INK, FC.ACC, FC.GREY, "#2e6f9e"


def mass_draws(s, br, a, geo, e_res, sets, rng):
    ch = np.load(os.path.join(R, "xp_cal", f"{SID}_chain_{br}.npy"))
    fs = min(s[br]["phot"]["fsG_map"], 1.0)
    th, sth, chi = map(np.array, zip(*[CA.astro_fit(a, geo, p, fs, e_res) for p in ch]))
    lw = -0.5 * chi + np.log(sth) + stats.norm.logcdf(th / sth)
    w = np.exp(lw - lw.max())
    w /= w.sum()
    i = rng.choice(len(ch), 20000, p=w)
    lo = stats.norm.cdf(-th[i] / sth[i])
    u = lo + rng.uniform(0, 1, len(i)) * (1 - lo)
    tj = th[i] + sth[i] * stats.norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
    return tj / (U.KAPPA * np.hypot(ch[i, 3], ch[i, 4]))


def grid_draws(br, rng, ext=(-0.05, 0.01, 0.01, 0.16, 0.01, 0.01)):
    G = np.load(os.path.join(R, "ulens023", f"grid_{br}_grid.npy"))
    pn, pe, th, sth, lna = G[:, 0], G[:, 1], G[:, 7], G[:, 8], G[:, 10]
    lne = -0.5 * ((pn - ext[0]) / ext[1]) ** 2 - 0.5 * ((pe - ext[3]) / ext[4]) ** 2
    lw = lna + lne
    w = np.exp(lw - lw.max())
    w /= w.sum()
    i = rng.choice(len(G), 20000, p=w)
    lo = stats.norm.cdf(-th[i] / sth[i])
    u = lo + rng.uniform(0, 1, len(i)) * (1 - lo)
    tj = th[i] + sth[i] * stats.norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
    return tj / (U.KAPPA * np.hypot(pn[i], pe[i]))


def main(out):
    s = json.load(open(os.path.join(R, "xp_cal", f"{SID}.json")))
    path = C.epoch_files()[SID]
    a = U.load_astrometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    br = max(s["branch_prob"], key=s["branch_prob"].get)
    P = s[br]["phot"]
    p, t0par = np.array(P["pmap"]), P["t0par"]
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.35))
    # (a) light curves: (F - F_b) / F_s, i.e. the magnification, for each band
    ax = axs[0]
    tt = np.linspace(p[0] - 500, p[0] + 500, 3000)
    gm = U.Geometry(tt, ra, dec, t0par)
    tau, beta, _, _ = U.trajectory(gm, p)
    ax.plot(tt - p[0], U.magnification(np.hypot(tau, beta)), "-", color=ACC, lw=0.9, zorder=1)
    for band, mk, col in (("g", "o", INK), ("bp", "s", BLUE), ("rp", "^", GREY)):
        ph = U.load_photometry(path) if band == "g" else U.load_photometry_band(path, band)
        ds = J.DS(band, ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))
        c = ds.lin(ds.A(p))
        A = (ph["f"] - c[1]) / c[0]
        m = np.abs(ph["t"] - p[0]) < 500
        ax.plot(ph["t"][m] - p[0], A[m], mk, ms=2.0, mfc="none" if band != "g" else col, mec=col, mew=0.5,
                label={"g": "$G$", "bp": "$G_{\\rm BP}$", "rp": "$G_{\\rm RP}$"}[band], zorder=2)
    # public ASAS-SN V light curve (ground-based observer), converted with its own source and blend flux
    import pandas as pd
    d = pd.read_csv(os.path.join(R, "..", "data", "asassn", "ulens023_AP53935397.csv"))
    d = d[(d.flux_err > 0) & (d.mag_err < 0.25)]
    t = d.hjd.values - U.JD0
    ds = J.DS("asassn", t, d.flux.values, d.flux_err.values, U.Geometry(t, ra, dec, t0par, scale=1.0))
    c = ds.lin(ds.A(p))
    m = np.abs(t - p[0]) < 500
    ax.plot(t[m] - p[0], ((d.flux.values - c[1]) / c[0])[m], "D", ms=1.6, mfc="none", mec="#b07a2a", mew=0.5,
            label="ASAS-SN $V$", zorder=1.5)
    # zoom on the peak, where a binary lens would show
    ins = ax.inset_axes([0.08, 0.50, 0.36, 0.46])
    tz = np.linspace(p[0] - 12, p[0] + 12, 600)
    gz = U.Geometry(tz, ra, dec, t0par)
    tz_, bz_, _, _ = U.trajectory(gz, p)
    ins.plot(tz - p[0], U.magnification(np.hypot(tz_, bz_)), "-", color=ACC, lw=0.8)
    for band, mk, col in (("g", "o", INK), ("bp", "s", BLUE), ("rp", "^", GREY)):
        ph = U.load_photometry(path) if band == "g" else U.load_photometry_band(path, band)
        dz = J.DS(band, ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))
        cz = dz.lin(dz.A(p))
        mz = np.abs(ph["t"] - p[0]) < 12
        ins.plot(ph["t"][mz] - p[0], ((ph["f"] - cz[1]) / cz[0])[mz], mk, ms=2.2,
                 mfc="none" if band != "g" else col, mec=col, mew=0.5)
    mz = np.abs(t - p[0]) < 12
    ins.plot(t[mz] - p[0], ((d.flux.values - c[1]) / c[0])[mz], "D", ms=2.0, mfc="none", mec="#b07a2a", mew=0.5)
    ins.set_xlim(-12, 12)
    ins.set_yscale("log")
    ins.set_ylim(6, 45)
    ins.tick_params(labelsize=5, length=1.5, pad=1)
    ins.set_yticks([10, 30])
    ins.set_yticklabels(["10", "30"])
    ins.minorticks_off()
    ins.set_xticks([-10, 0, 10])
    ax.set_yscale("log")
    ax.set_xlim(-500, 500)
    ax.set_ylim(0.8, 50)
    ax.set_xlabel(r"$t-t_0$ (d)")
    ax.set_ylabel(r"$(F-F_{\rm b})/F_{\rm s}$")
    ax.legend(frameon=False, fontsize=6, loc="upper right", handletextpad=0.2, borderaxespad=0.2)
    ax.set_title(rf"(a) $\pi_{{\rm E}}={P['piE'][1]:.3f}$, $t_{{\rm E}}={P['tE'][1]:.0f}$ d, $f_s={P['fsG_map']:.2f}$",
                 fontsize=7.5)
    # (b) direction test
    ax = axs[1]
    phi, z, Cp, th, eth = FC.rotation_curve(SID, P)
    phi = (phi + 180) % 360 - 180
    o = np.argsort(phi)
    ax.axhline(0, color="0.75", lw=0.5)
    ax.axvline(0, color=ACC, lw=0.6, ls=":")
    ax.plot(phi[o], (z[0] * Cp)[o], "-", color=ACC, lw=1.0)
    ax.plot(phi[o], z[o], "o", ms=2.2, color=INK)
    ax.set_xlim(-180, 180)
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_xlabel(r"trajectory rotated by $\phi$ (deg)")
    ax.set_ylabel(r"$\theta_{\rm E}/\sigma$")
    ax.set_title(rf"(b) $\theta_{{\rm E}}={th:.2f}\pm{eth:.2f}$ mas", fontsize=7.5)
    # (c) mass posterior
    ax = axs[2]
    ph = U.load_photometry(path)
    sets = [J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = E.wls(E.design(a), a["w"], e_ast)
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * E.calib_k(a["g_mag"])
    rng = np.random.default_rng(4)
    bins = np.linspace(0, 4, 41)
    for b, ls, lab in (("p", "-", r"$u_0>0$"), ("m", "--", r"$u_0<0$")):
        Mj = mass_draws(s, b, a, geo, e_res, sets, rng)
        ax.hist(Mj, bins, density=True, histtype="step", color=INK, ls=ls, lw=0.9,
                label=f"dark, {lab} ({s['branch_prob'][b]:.2f})")
    Mg = np.r_[grid_draws("p", rng), grid_draws("m", rng)]
    ax.hist(Mg, bins, density=True, histtype="step", color=BLUE, lw=0.9, label="dark, ground $\\pi_{\\rm E}$")
    # the self-consistent luminous main-sequence lens (luminous_lens_test.py), which fits equally well
    lum = json.load(open(os.path.join(R, "ulens023", "luminous_lens.json")))
    best = [g["best_possible"]["M"] for b in "pm" for g in lum["branches"][b]["ms_grid"]]
    ax.axvspan(min(best), max(best), facecolor="none", edgecolor=ACC, hatch="////", lw=0.0, zorder=0,
               label="luminous MS lens")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.9)
    ax.set_xlim(0, 4)
    ax.set_xlabel(r"lens mass ($M_\odot$)")
    ax.set_ylabel("posterior density")
    ax.legend(frameon=False, fontsize=6, loc="upper right", bbox_to_anchor=(1.0, 1.0))
    ax.set_title("(c) lens mass: dark or luminous", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(out)


if __name__ == "__main__":
    main(sys.argv[1])
