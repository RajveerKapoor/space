"""Gaia DR4 astrometric theta_E along the published ground+Gaia photometric trajectories of Gaia Science Alerts
microlensing events (Wicker et al. 2026, Tables 3-5: t0, u0, tE, piE_N, piE_E, f_b/f_s), and the lens masses
M = theta_E / (kappa pi_E) they imply.

For every event in gaiadr4.vari_microlensing and every published model:
 - Gaia G photometry: chi2 of the published trajectory (source and blend fluxes refitted) minus the chi2 of the
   best Gaia-only fit with the same u0 sign (errors rescaled at the best fit): the tension between the published
   trajectory and Gaia's own light curve;
 - astrometry: theta_E along the published trajectory (dilution from the published f_b/f_s), with the calibrated
   transit-level errors;
 - mass: draws of (piE_N, piE_E) from the published split-normal errors, each trajectory weighted by the astrometric
   likelihood marginalised over theta_E >= 0, theta_E from its truncated normal.
The u0 sign convention of the published fits need not match ours, so both signs are evaluated and the one Gaia's
photometry prefers is reported (both, for events with two published models).

usage: python wicker_dr4.py out.csv
"""
import json
import os
import sys

import numpy as np
from scipy import stats

import common as C
import event_audit as E
import joint_fit as J
import ulens as U

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(HERE, "..", "data", "ext")
HJD_OFFSET = 5197.5  # HJD - 2450000 -> epoch-data time (JD - 2455197.5)


def v(x):
    return x[0] if isinstance(x, list) else x


def errs(x):
    return (x[1], x[2]) if isinstance(x, list) else (1e-3, 1e-3)


def main(out):
    rows = json.load(open(os.path.join(EXT, "wicker2026_table3to5.json")))
    xm = json.load(open(os.path.join(EXT, "wicker2026_dr3_xmatch.json")))
    ml = C.ml_table()
    files = C.epoch_files()
    res = []
    rng = np.random.default_rng(5)
    for r in rows:
        sids = [c["source_id"] for c in sorted(xm.get(r["name"], []), key=lambda c: c["g"]) if c["source_id"] in ml.index]
        if not sids or sids[0] not in files:
            continue
        sid = sids[0]
        row = ml.loc[sid]
        a = U.load_astrometry(files[sid])
        ph = U.load_photometry(files[sid])
        ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
        t0 = v(r["t0"]) - HJD_OFFSET
        t0par = round(t0)
        ds = J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))
        geo = U.Geometry(a["t"], ra, dec, t0par)
        e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
        _, _, chi5 = E.wls(E.design(a), a["w"], e_ast)
        e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * E.calib_k(a["g_mag"])
        fbfs = v(r["fbfs"])
        fs_pub = float(np.clip(1 / (1 + fbfs), 0.02, 1.0)) if fbfs > -1 else 1.0
        pn, pe = v(r["piEN"]), v(r["piEE"])
        for sign in (1, -1):
            p = [t0, sign * abs(v(r["u0"])), v(r["tE"]), pn, pe]
            # Gaia photometry: best free fit with this sign, then the published trajectory
            for d in [ds]:
                d.scale, d.keep = 1.0, np.ones(len(d.t), bool)
            M = J.Joint([ds], sign)
            b = M.fit(t0, v(r["tE"]))
            if b is None:
                continue
            J.rescale_and_clip([ds], b.x)
            b = M.fit(b.x[0], b.x[2])
            chi_best = float((ds.resid_full(b.x)[0][ds.keep] ** 2).sum())
            rr, c = ds.resid_full(p)
            chi_pub = float((rr[ds.keep] ** 2).sum())
            fs_gaia = c[0] / (c[0] + c[1]) if (c[0] + c[1]) else np.nan
            tm, _ = E.lens_template(a, geo, p, fs_pub)
            coef, cov, _ = E.wls(E.design(a, [tm]), a["w"], e_res)
            th, sth = coef[5], np.sqrt(cov[5, 5])
            # mass posterior with the published pi_E errors
            n = 400
            lo_n, hi_n = errs(r["piEN"])
            lo_e, hi_e = errs(r["piEE"])
            zn, ze = rng.normal(size=n), rng.normal(size=n)
            dn = pn + np.where(zn < 0, lo_n, hi_n) * zn
            de = pe + np.where(ze < 0, lo_e, hi_e) * ze
            T, S, L = [], [], []
            for qn, qe in zip(dn, de):
                q = [t0, p[1], p[2], qn, qe]
                tq, _ = E.lens_template(a, geo, q, fs_pub)
                cq, cvq, chq = E.wls(E.design(a, [tq]), a["w"], e_res)
                sq = np.sqrt(cvq[5, 5])
                T.append(cq[5]), S.append(sq), L.append(-0.5 * chq + np.log(sq) + stats.norm.logcdf(cq[5] / sq))
            T, S, L = map(np.array, (T, S, L))
            w = np.exp(L - L.max())
            w /= w.sum()
            idx = rng.choice(n, 4000, p=w)
            lo = stats.norm.cdf(-T[idx] / S[idx])
            u = lo + rng.uniform(0, 1, len(idx)) * (1 - lo)
            tj = T[idx] + S[idx] * stats.norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
            pij = np.hypot(dn[idx], de[idx])
            Mj = tj / (U.KAPPA * pij)
            pc = lambda x, q=(16, 50, 84): [round(float(y), 3) for y in np.percentile(x, q)]
            res.append(dict(name=r["name"], model=r["mod"], source_id=sid, g=round(a["g_mag"], 2), u0_sign=sign,
                            tE=p[2], u0=p[1], piE=round(float(np.hypot(pn, pe)), 3), fs_pub=round(fs_pub, 3),
                            fs_gaia=round(float(fs_gaia), 3), dchi2_phot=round(chi_pub - chi_best, 1),
                            thetaE=round(float(th), 3), thetaE_err=round(float(sth), 3), z=round(float(th / sth), 2),
                            M16=pc(Mj)[0], M50=pc(Mj)[1], M84=pc(Mj)[2], M97=round(float(np.percentile(Mj, 97.7)), 3),
                            thetaE_post=pc(tj), P_M_gt2=round(float(np.mean(Mj > 2)), 3),
                            P_M_gt3=round(float(np.mean(Mj > 3)), 3)))
            print(json.dumps(res[-1]), flush=True)
    import pandas as pd
    d = pd.DataFrame(res)
    # keep, per event and published model, the u0 sign Gaia's photometry prefers
    d["best_sign"] = d.groupby(["name", "model"]).dchi2_phot.transform("min") == d.dchi2_phot
    d.to_csv(out, index=False)


if __name__ == "__main__":
    main(sys.argv[1])
