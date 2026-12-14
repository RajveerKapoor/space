"""Self-consistent luminous-lens test over the joint photometric posterior of a candidate_audit run.

luminous_lens_test.py compares a dark and a luminous lens at the photometric best fit. When the best fit is
unblended (f_s >= 1) but the posterior allows blending, that is not enough: a luminous lens needs blend light, and the
draws that have it may fit the astrometry as well as the dark lens. Here every draw of the photometric posterior
(t0, u0, tE, pi_E,N, pi_E,E; the G-band source fraction f_s follows from the linear flux fit) is tested:

  dark lens      theta_E free, blend light at the source position (the diluted template);
  luminous lens  a main-sequence star of mass M on a grid: theta_E = kappa M pi_E, D_L = 1/(theta_E pi_E + pi_S),
                 G_L = M_G(M) + 5 log10(100 D_L) + A_L(D_L) (field-star extinction percentile), f_L = flux fraction
                 of G_L, allowed only if f_L <= 1 - f_s; the rest of the blend (1 - f_s - f_L) is unrelated light at
                 the source position. No free parameter besides M.

For each hypothesis the total chi^2 (photometric + astrometric) is minimised over draws (and over M), and the
posterior-averaged astrometric likelihoods are compared with flat priors: theta_E uniform on [0, THMAX] mas for the dark
lens, M uniform on the grid for the luminous one.

usage: python luminous_posterior.py rundir source_id branch piS piS_sd field.csv pct out.json [ztf.csv ...]
(set GAIA_XP=1 when the run used Gaia BP/RP, as candidate_audit does)
"""
import json
import os
import sys

import numpy as np
from scipy import stats
from scipy.special import logsumexp

import candidate_audit as CA
import common as C
import joint_fit as J
import lens_light as LL
import luminous_lens_test as LT
import ulens as U

THMAX = 10.0
MGRID = np.arange(0.2, 3.01, 0.05)


def main(rundir, sid, br, pis_m, pis_s, field, pct, out, ztf, ndraw=1500):
    ml = C.ml_table()
    row = ml.loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s = json.load(open(os.path.join(rundir, f"{sid}.json")))
    t0par = s[br]["phot"]["t0par"]
    sets = [J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    if os.environ.get("GAIA_XP"):
        for band in ("bp", "rp"):
            x = U.load_photometry_band(path, band)
            if len(x["t"]) >= 20:
                sets.append(J.DS(f"Gaia_{band.upper()}", x["t"], x["f"], x["fe"], U.Geometry(x["t"], ra, dec, t0par)))
    for z in ztf:
        sets += J.load_ztf(z, ra, dec, t0par)
    sign = 1 if br == "p" else -1
    M = CA.Model(sets, sign)
    b = M.fit(row.paczynski2_tmax, max(row.paczynski2_te, 5))
    J.rescale_and_clip(sets, b.x)
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = CA.E.wls(CA.E.design(a), a["w"], e_ast)
    CA.E.ERR_K = CA.E.calib_k(a["g_mag"])
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * CA.E.ERR_K
    g_base = row.paczynski2_g0
    gx, gy = LL.field_extinction(field, pct)

    ch = np.load(os.path.join(rundir, f"{sid}_chain_{br}.npy"))
    rng = np.random.default_rng(5)
    ch = ch[rng.choice(len(ch), min(ndraw, len(ch)), replace=False)]
    rows = []
    for p in ch:
        chi_ph = 0.0
        fsG = None
        for k, ds in enumerate(sets):
            r, fl = ds.resid_full(p)
            chi_ph += float(np.sum(r[ds.keep] ** 2))
            if k == 0:
                fsG = fl[0] / (fl[0] + fl[1])
        fs = min(fsG, 1.0)
        pie = float(np.hypot(p[3], p[4]))
        tm0 = LT.template(a, geo, p, fs, 0.0)
        c, cov, chi_d = CA.E.wls(CA.E.design(a, [tm0]), a["w"], e_res)
        th, sth = float(c[5]), float(np.sqrt(cov[5, 5]))
        # log of the theta_E-marginal astrometric likelihood (flat prior on [0, THMAX]) relative to exp(-chi_d/2)
        lmarg_d = (np.log(np.sqrt(2 * np.pi) * sth / THMAX)
                   + np.log(max(stats.norm.cdf((THMAX - th) / sth) - stats.norm.cdf(-th / sth), 1e-300)))
        chis_l, Ms = [], []
        for Mx in MGRID:
            theta = U.KAPPA * Mx * pie
            dl = 1 / (theta * pie + max(pis_m, 0.02))
            gl = float(np.interp(Mx, LL.MS_MASS, LL.MS_MG) + 5 * np.log10(100 * dl) + np.interp(dl, gx, gy))
            fl_ = 10 ** (-0.4 * (gl - g_base))
            if fl_ > 1 - fs:
                continue
            chis_l.append(LT.chi2_fixed(a, LT.template(a, geo, p, fs, fl_), theta, e_res))
            Ms.append(Mx)
        chis_l = np.array(chis_l)
        rows.append(dict(chi_ph=chi_ph, fs=float(fsG), pie=pie, th=th, sth=sth, chi_d=float(chi_d), lmarg_d=float(lmarg_d),
                         chi_l=float(chis_l.min()) if len(chis_l) else np.inf,
                         M_l=float(Ms[int(np.argmin(chis_l))]) if len(chis_l) else np.nan,
                         lmarg_l=float(logsumexp(-0.5 * (chis_l - chi_d)) - np.log(len(MGRID))) if len(chis_l) else -np.inf))
    R = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    tot_d = R["chi_ph"] + R["chi_d"]
    tot_l = R["chi_ph"] + R["chi_l"]
    i_d, i_l = int(np.argmin(tot_d)), int(np.argmin(tot_l))
    # posterior-averaged astrometric likelihoods (the chain samples the photometric posterior)
    ref = R["chi_d"].min()
    lz_d = logsumexp(-0.5 * (R["chi_d"] - ref) + R["lmarg_d"]) - np.log(len(rows))
    lz_l = logsumexp(-0.5 * (R["chi_d"] - ref) + R["lmarg_l"]) - np.log(len(rows))
    q = lambda x: np.round(np.percentile(x[np.isfinite(x)], [16, 50, 84]), 3).tolist() if np.isfinite(x).any() else None
    res = dict(source_id=sid, branch=br, piS=[pis_m, pis_s], field=field, pct=pct, G_base=float(g_base), ndraw=len(rows),
               frac_draws_luminous_possible=float(np.isfinite(R["chi_l"]).mean()),
               fsG=q(R["fs"]),
               best_dark=dict(chi_tot=float(tot_d[i_d]), chi_ph=float(R["chi_ph"][i_d]), chi_astro=float(R["chi_d"][i_d]),
                              thetaE=float(R["th"][i_d]), thetaE_err=float(R["sth"][i_d]), fsG=float(R["fs"][i_d]),
                              M=float(R["th"][i_d] / (U.KAPPA * R["pie"][i_d]))),
               best_luminous=dict(chi_tot=float(tot_l[i_l]), chi_ph=float(R["chi_ph"][i_l]),
                                  chi_astro=float(R["chi_l"][i_l]), M=float(R["M_l"][i_l]), fsG=float(R["fs"][i_l])),
               dchi2_luminous_minus_dark=float(tot_l[i_l] - tot_d[i_d]),
               log_bayes_dark_over_luminous=float(lz_d - lz_l),
               M_luminous_best_per_draw=q(R["M_l"]))
    print(json.dumps(res, indent=1))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    v = sys.argv[1:]
    main(v[0], int(v[1]), v[2], float(v[3]), float(v[4]), v[5], float(v[6]), v[7], v[8:])
