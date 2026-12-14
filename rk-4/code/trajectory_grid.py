"""Profile the microlens parallax of one event on a (piE_N, piE_E) grid, with Gaia DR4 G photometry and the
transit-level AL astrometry, so that an external photometric pi_E (e.g. from ground follow-up) can be tested
against, and combined with, the Gaia data.

For every grid point the photometric parameters (t0, u0, tE; source and blend fluxes linear) are re-optimised on
the Gaia G light curve (errors rescaled at the global best fit); the astrometric template along that trajectory
then gives theta_E, its error (calibrated k(G)) and the astrometric chi2 marginalised over theta_E >= 0.

usage: python trajectory_grid.py out.json source_id sign [piEN piEN_lo piEN_hi piEE piEE_lo piEE_hi]
  (the optional external pi_E is a split-normal prior in each component, 16th/84th percentile errors)
"""
import json
import sys

import numpy as np
from scipy import stats
from scipy.optimize import least_squares

import common as C
import event_audit as E
import joint_fit as J
import ulens as U


def main(out, sid, sign, ext=None, grid=np.arange(-0.40, 0.4001, 0.01)):
    ml = C.ml_table()
    row = ml.loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = row.t0par
    ds = J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = E.wls(E.design(a), a["w"], e_ast)
    s_ast = np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * E.calib_k(a["g_mag"])
    e_res = e_ast * s_ast
    M = J.Joint([ds], sign)
    b = M.fit(row.paczynski2_tmax, row.paczynski2_te)
    J.rescale_and_clip([ds], b.x)
    b = M.fit(b.x[0], b.x[2])
    best = b.x

    def fit_fixed(pn, pe, x0):
        f = lambda q: ds.resid_full([q[0], q[1], q[2], pn, pe])[0][ds.keep]
        lo, hi = [x0[0] - 50, 0 if sign > 0 else -2, 5], [x0[0] + 50, 2 if sign > 0 else 0, 2000]
        r = least_squares(f, np.clip(x0[:3], np.array(lo) + 1e-6, np.array(hi) - 1e-6), bounds=(lo, hi))
        return r.x, 2 * r.cost

    rows = []
    for pn in grid:
        for pe in grid:
            q, chi_p = fit_fixed(pn, pe, best)
            p = [q[0], q[1], q[2], pn, pe]
            c = ds.resid_full(p)[1]
            fs = min(c[0] / (c[0] + c[1]), 1.0)
            if fs <= 0.02:
                continue
            tm, _ = E.lens_template(a, geo, p, fs)
            coef, cov, chi_a = E.wls(E.design(a, [tm]), a["w"], e_res)
            th, sth = coef[5], np.sqrt(cov[5, 5])
            lnL_a = -0.5 * chi_a + np.log(sth) + stats.norm.logcdf(th / sth)
            rows.append((pn, pe, *q, fs, chi_p, th, sth, chi_a, lnL_a))
    R = np.array(rows)
    np.save(out.replace(".json", "_grid.npy"), R)
    pn, pe, chi_p, th, sth, lnLa = R[:, 0], R[:, 1], R[:, 6], R[:, 7], R[:, 8], R[:, 10]
    lnLp = -0.5 * (chi_p - chi_p.min())
    lnLext = np.zeros(len(R))
    if ext is not None:
        def sn(x, m, lo, hi):
            s = np.where(x < m, lo, hi)
            return -0.5 * ((x - m) / s) ** 2
        lnLext = sn(pn, ext[0], ext[1], ext[2]) + sn(pe, ext[3], ext[4], ext[5])
    piE = np.hypot(pn, pe)

    def post(lnL, label, ndraw=40000, seed=3):
        w = np.exp(lnL - lnL.max())
        w /= w.sum()
        rng = np.random.default_rng(seed)
        i = rng.choice(len(R), ndraw, p=w)
        # jitter within the grid cell, theta_E from its truncated normal
        h = 0.5 * (grid[1] - grid[0])
        jn = pn[i] + rng.uniform(-h, h, ndraw)
        je = pe[i] + rng.uniform(-h, h, ndraw)
        lo = stats.norm.cdf(-th[i] / sth[i])
        u = lo + rng.uniform(0, 1, ndraw) * (1 - lo)
        tj = th[i] + sth[i] * stats.norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
        pj = np.hypot(jn, je)
        Mj = tj / (U.KAPPA * pj)
        q = lambda x: [round(float(v), 4) for v in np.percentile(x, [2.3, 16, 50, 84, 97.7])]
        return dict(label=label, piE=q(pj), thetaE=q(tj), M=q(Mj), P_M_gt2=float(np.mean(Mj > 2)),
                    P_M_gt3=float(np.mean(Mj > 3)), P_M_gt5=float(np.mean(Mj > 5)),
                    piEN=q(jn), piEE=q(je), pirel=q(tj * pj))

    k_best = np.argmin(chi_p)
    res = dict(source_id=sid, sign=sign, n_phot=int(ds.keep.sum()), phot_err_scale=float(ds.scale),
               astro_err_scale=float(s_ast), best_phot=dict(zip(["piEN", "piEE", "t0", "u0", "tE", "fs"],
                                                                 map(float, R[k_best, :6]))),
               posteriors=[post(lnLp + lnLa, "Gaia phot + astrometry")])
    if ext is not None:
        k = np.argmin((pn - ext[0]) ** 2 + (pe - ext[3]) ** 2)
        res["at_external"] = dict(zip(["piEN", "piEE", "t0", "u0", "tE", "fs", "dchi2_phot", "thetaE", "thetaE_err",
                                       "chi2_astro"], map(float, [*R[k, :6], chi_p[k] - chi_p.min(), *R[k, 7:10]])))
        res["at_external"]["dchi2_astro_vs_best"] = float(R[k, 9] - R[:, 9].min())
        res["posteriors"] += [post(lnLext + lnLa, "external pi_E + astrometry"),
                              post(lnLext + lnLp + lnLa, "external pi_E + Gaia phot + astrometry"),
                              post(lnLext, "external pi_E only (theta_E unweighted)")]
        # tension: chi2 between the Gaia-photometric profile and the external prior
        res["dchi2_phot_at_ext_best"] = float(chi_p[k] - chi_p.min())
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    import os
    E.ERR_K = 1.0
    ext = [float(x) for x in sys.argv[4:10]] if len(sys.argv) >= 10 else None
    kw = {}
    if os.environ.get("GRID"):  # "lo,hi,step": the same range in both components
        lo, hi, st = map(float, os.environ["GRID"].split(","))
        kw["grid"] = np.arange(lo, hi + st / 2, st)
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), ext, **kw)
