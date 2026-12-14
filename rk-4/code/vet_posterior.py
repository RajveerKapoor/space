"""Joint posterior with a per-draw source fraction, and the astrometric battery at the best joint draws.

candidate_audit.py dilutes the astrometric template of every photometric draw with the source fraction of the MAP
draw. When f_s is poorly constrained (a range from strongly blended to unblended) that is not adequate: here every
draw uses its own G-band f_s. The joint weights are as in candidate_audit.py (theta_E >= 0 marginal likelihood, flat
prior). The astrometric battery (Student-t, leave-one-scan-out, blend-shift, rotation null test) is then run along the
trajectories of the NTOP draws with the highest joint posterior (photometric + astrometric).

usage: python vet_posterior.py rundir source_id branch out.json [ztf.csv ...]   (GAIA_XP=1 as in the run)
"""
import json
import os
import sys

import numpy as np
from scipy import stats

import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U

NTOP = 25


def main(rundir, sid, br, out, ztf):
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
    ch = np.load(os.path.join(rundir, f"{sid}_chain_{br}.npy"))
    fs, chi_ph, th, sth, chi_a = [], [], [], [], []
    for p in ch:
        c2 = 0.0
        for k, ds in enumerate(sets):
            r, fl = ds.resid_full(p)
            c2 += float(np.sum(r[ds.keep] ** 2))
            if k == 0:
                f_ = fl[0] / (fl[0] + fl[1])
        fs.append(f_)
        chi_ph.append(c2)
        t_, s_, c_ = CA.astro_fit(a, geo, p, min(f_, 1.0), e_res)
        th.append(t_), sth.append(s_), chi_a.append(c_)
    fs, chi_ph, th, sth, chi_a = map(np.array, (fs, chi_ph, th, sth, chi_a))
    logw = -0.5 * chi_a + np.log(sth) + stats.norm.logcdf(th / sth)
    w = np.exp(logw - logw.max())
    w /= w.sum()
    rng = np.random.default_rng(11)
    idx = rng.choice(len(ch), 4000, p=w)
    lo = stats.norm.cdf(-th[idx] / sth[idx])
    uu = lo + rng.uniform(0, 1, len(idx)) * (1 - lo)
    thj = th[idx] + sth[idx] * stats.norm.ppf(np.clip(uu, 1e-12, 1 - 1e-12))
    pie = np.hypot(ch[:, 3], ch[:, 4])
    Mj = thj / (U.KAPPA * pie[idx])
    q = lambda x, v=(2.3, 16, 50, 84, 97.7): [round(float(y), 3) for y in np.nanpercentile(x, v)]
    # astrometric battery along the best joint draws
    post = -0.5 * (chi_ph + chi_a)
    top = np.argsort(post)[::-1][:NTOP]
    bat = []
    for i in top:
        r, loo, z = CA.E.astrometric_audit(a, geo, ch[i], min(fs[i], 1.0))
        bat.append(dict(fs=round(float(fs[i]), 3), tE=round(float(ch[i, 2]), 1), piE=round(float(pie[i]), 4),
                        thetaE=round(r["thetaE"], 3), err=round(r["thetaE_err"], 3),
                        z=round(r["thetaE"] / r["thetaE_err"], 2), thetaE_t=round(r["thetaE_t"], 3),
                        loo_min=round(r["loo_min"], 3), loo_min_err=round(r["loo_min_err"], 3),
                        blendshift=round(r["thetaE_blendshift"], 3), blendshift_err=round(r["thetaE_blendshift_err"], 3),
                        z_phys=round(r["z_phys"], 2), z_rot_best=round(r["z_rot_best"], 2), phi_rot_best=r["phi_rot_best"],
                        frac_rot_exceed=round(r["frac_rot_exceed"], 3),
                        M=round(float(r["thetaE"] / (U.KAPPA * pie[i])), 2),
                        alpha_deg=round(float(np.degrees(np.arctan2(ch[i, 4], ch[i, 3]))), 1),
                        dchi2_post=round(float(-2 * (post[i] - post[top[0]])), 2)))
    keys = ("z", "loo_min", "frac_rot_exceed", "M", "fs", "alpha_deg")
    res = dict(source_id=sid, branch=br, ess=float(1 / (w ** 2).sum()), fsG_joint=q(fs[idx]), thetaE_joint=q(thj),
               piE_joint=q(pie[idx]), M_joint=q(Mj), P_M_gt2=float(np.mean(Mj > 2)), P_M_gt3=float(np.mean(Mj > 3)),
               P_M_gt5=float(np.mean(Mj > 5)), alpha_joint_deg=q(np.degrees(np.arctan2(ch[idx, 4], ch[idx, 3]))),
               alpha_phot_deg=q(np.degrees(np.arctan2(ch[:, 4], ch[:, 3]))),
               top_draws_median={k: float(np.median([d[k] for d in bat])) for k in keys},
               loo_sig_median=float(np.median([d["loo_min"] / d["loo_min_err"] for d in bat])),
               top_draws=bat)
    print(json.dumps({k: v for k, v in res.items() if k != "top_draws"}, indent=1))
    for d in bat[:8]:
        print(d)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    v = sys.argv[1:]
    main(v[0], int(v[1]), v[2], v[3], v[4:])
