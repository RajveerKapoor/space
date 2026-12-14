"""Compare the standard (f_s,G > 0.5) and extreme-blending (free f_s,G) photometric modes of one event on equal
terms: the same Gaia G error scale (from the better mode), photometric chi2 at each mode's best fit, and the
astrometric marginal likelihood of each mode's trajectory (theta_E flat in [0, 10] mas).

usage: python mode_compare.py source_id branch(p|m) [ztf.csv ...]
"""
import sys

import numpy as np
from scipy import stats

import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U


def best(sets, sign, row, fsmin):
    CA.FS_MIN = fsmin
    M = CA.Model(sets, sign)
    b = M.fit(row.paczynski2_tmax, max(row.paczynski2_te, 5))
    return M, b.x


def main(sid, br, ztf):
    row = C.ml_table().loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = row.t0par if np.isfinite(row.t0par) else row.paczynski2_tmax
    sets = [J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    for z in ztf:
        sets += J.load_ztf(z, ra, dec, t0par)
    sign = 1 if br == "p" else -1
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = CA.E.wls(CA.E.design(a), a["w"], e_ast)
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5)))
    res = {}
    for name, fsmin in (("extreme", 0.02), ("standard", 0.5)):
        for d in sets:
            d.scale, d.keep = 1.0, np.ones(len(d.t), bool)
        M, x = best(sets, sign, row, fsmin)
        res[name] = (M, x)
    # common error scale from the better (lower raw chi2) mode
    chi = {k: v[0].chi2(v[1]) for k, v in res.items()}
    ref = min(chi, key=chi.get)
    J.rescale_and_clip(sets, res[ref][1])
    for name, fsmin in (("extreme", 0.02), ("standard", 0.5)):
        CA.FS_MIN = fsmin
        M = CA.Model(sets, sign)
        x = M.fit(res[name][1][0], res[name][1][2]).x
        fs = (lambda c: c[0] / (c[0] + c[1]))(sets[0].resid_full(x)[1])
        th, sth, chia = CA.astro_fit(a, geo, x, min(fs, 1.0), e_res)
        # log of (1/10) int_0^10 exp(-chi2(theta)/2) dtheta
        logZa = -0.5 * chia + np.log(sth * np.sqrt(2 * np.pi) / 10) + np.log(
            stats.norm.cdf((10 - th) / sth) - stats.norm.cdf(-th / sth) + 1e-300)
        print(f"{name:8s}: chi2_phot {M.chi2(x):8.2f} (n={sum(d.keep.sum() for d in sets)}) tE {x[2]:7.1f} u0 {x[1]:+.3f} "
              f"piE {np.hypot(x[3], x[4]):.3f} fsG {fs:.2f} | thetaE {th:.2f}+-{sth:.2f} logZ_astro {logZa:.2f}")
        res[name] = (M.chi2(x), logZa)
    d_phot = -0.5 * (res["standard"][0] - res["extreme"][0])
    d_ast = res["standard"][1] - res["extreme"][1]
    print(f"ln odds standard:extreme = phot {d_phot:+.2f} + astro {d_ast:+.2f} = {d_phot + d_ast:+.2f} "
          f"(error scale from the {ref} mode)")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3:])
