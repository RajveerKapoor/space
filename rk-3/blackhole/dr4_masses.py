"""Companion masses for RV-confirmed DR4 astrometric orbits, independent of Gaia's mass chain.

For each source, with P, e, omega, T_peri and i from the Gaia DR4 astrometric orbit:
  * fit the DR4 epoch RVs for (gamma, K) with the orbit shape fixed (both omega signs; the better one),
    and get sigma_K from the covariance, inflated by sqrt(reduced chi^2) when > 1;
  * f(M) = 1.0361e-7 (1 - e^2)^1.5 K^3 P             [Msun; K in km/s, P in days];
  * M2_floor = f(M) / sin^3 i  -- the companion mass for a massless primary, i.e. a hard lower limit
    that does not depend on the (giant-star) primary mass at all;
  * M2(m1) solving M2^3 sin^3 i / (m1 + M2)^2 = f(M) for Gaia's m1 and its 16-84% range;
  * the dynamical parallax for a dark companion, plx_dyn = a0 / a1 with
    a1 = K P sqrt(1 - e^2) / (2 pi sin i), compared with the orbit's trigonometric parallax
    (a luminous companion shrinks the photocentre orbit: plx_dyn < plx_trig).
Monte Carlo over K (fit error), i, a0 and parallax (Gaia errors) and m1.

usage: python dr4_masses.py orbits_csv masses_csv out_csv source_id [...]
  orbits_csv needs: source_id, period, eccentricity, arg_periastron, t_periastron, inclination,
  inclination_error, semi_major_axis, semi_major_axis_error, parallax_o, parallax_error_o
  masses_csv needs: source_id, m1, m1_lower, m1_upper
"""
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from dr4_epoch import clean, fetch_rvs, rv_model

AU_KM = 1.495978707e8
J2017_5 = 2739.375


def fit_K(row, ep):
    c = clean(ep)
    if len(c) < 8:  # too few valid epochs: also use reason-8/512 epochs (see dr4_epoch.clean)
        c = clean(ep, lenient=True)
    t, v, e = c.obs_time_rv.values, c.radial_velocity.values, c.radial_velocity_error.values
    shape = rv_model(t, row.period, 1.0, row.eccentricity, np.radians(row.arg_periastron),
                     row.t_periastron + J2017_5, 0.0)
    best = None
    for sgn in (1, -1):
        A = np.vstack([np.ones_like(t), sgn * shape]).T
        Aw = A / e[:, None]
        coef, *_ = np.linalg.lstsq(Aw, v / e, rcond=None)
        chi2 = (((v - A @ coef) / e) ** 2).sum()
        if best is None or chi2 < best[0]:
            cov = np.linalg.inv(Aw.T @ Aw)
            best = (chi2, coef, cov, sgn)
    chi2, coef, cov, sgn = best
    red = chi2 / max(1, len(t) - 2)
    sK = np.sqrt(cov[1, 1]) * np.sqrt(max(1.0, red))
    return coef[1], sK, red, len(t)


def m2_solve(f_sini, m1):
    return brentq(lambda m2: m2 ** 3 / (m1 + m2) ** 2 - f_sini, 1e-4, 1e4)


def main(orbits, masses, out, ids, nmc=4000, seed=1):
    rng = np.random.default_rng(seed)
    o = pd.read_csv(orbits).drop_duplicates("source_id").set_index("source_id")
    m = pd.read_csv(masses).drop_duplicates("source_id").set_index("source_id")
    ep = fetch_rvs(ids)
    rows = []
    for sid in ids:
        r, mm = o.loc[sid], m.loc[sid]
        K, sK, red, n = fit_K(r, ep[ep.source_id == sid])
        Ks = np.abs(rng.normal(K, sK, nmc))
        inc = np.radians(rng.normal(r.inclination, r.inclination_error if np.isfinite(r.inclination_error) else 5.0, nmc))
        sini = np.clip(np.abs(np.sin(inc)), 0.05, 1)
        a0 = rng.normal(r.semi_major_axis, r.semi_major_axis_error, nmc)
        plx = rng.normal(r.parallax_o, r.parallax_error_o, nmc)
        P, e = r.period, r.eccentricity
        f = 1.0361e-7 * (1 - e ** 2) ** 1.5 * Ks ** 3 * P
        floor = f / sini ** 3
        lo, hi = mm.m1_lower if np.isfinite(mm.m1_lower) else 0.8 * mm.m1, mm.m1_upper if np.isfinite(mm.m1_upper) else 1.2 * mm.m1
        m1s = np.clip(rng.normal(mm.m1, (hi - lo) / 2, nmc), 0.1, None)
        m2 = np.array([m2_solve(a, b) for a, b in zip(floor, m1s)])
        a1_au = Ks * P * 86400 * np.sqrt(1 - e ** 2) / (2 * np.pi * sini) / AU_KM
        plx_dyn = a0 / a1_au
        q = lambda x, p: float(np.nanpercentile(x, p))
        rows.append(dict(source_id=sid, n_rv=n, P=P, e=e, inc=r.inclination, K=K, K_err=sK, red_chi2=red,
                         fM=q(f, 50), M2_floor_16=q(floor, 16), M2_floor_50=q(floor, 50),
                         m1=mm.m1, M2_16=q(m2, 16), M2_50=q(m2, 50), M2_84=q(m2, 84),
                         P_M2_gt_3=float(np.mean(m2 > 3)), P_floor_gt_3=float(np.mean(floor > 3)),
                         plx_trig=r.parallax_o, plx_trig_err=r.parallax_error_o,
                         plx_dyn_16=q(plx_dyn, 16), plx_dyn_50=q(plx_dyn, 50), plx_dyn_84=q(plx_dyn, 84)))
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], [int(x) for x in sys.argv[4:]])
