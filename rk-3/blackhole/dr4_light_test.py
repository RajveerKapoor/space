"""Luminous-companion test for RV-confirmed DR4 astrometric orbits.

Photocentre orbit a0 = a (B - beta) and the star's orbit a1 = a B, where B = M2 / (M1 + M2) and beta is the
companion's fraction of the G-band light. The DR4 epoch RVs measure a1 (K, with P, e, i from astrometry), so
    beta_obs = B (1 - a0 / (a1 * parallax)).
This is compared with the light an ordinary companion of the inferred mass would give:
  * one main-sequence star of mass M2, and
  * two main-sequence stars of M2 / 2 each (an inner binary, the usual way to hide mass),
using a main-sequence mass -> M_G relation (Mamajek's table, V ~ G) and the primary's absolute magnitude from Gaia
(G, parallax, A_G), corrected for the companion's own share of the light.
A dark-companion candidate needs beta_obs well below both predictions.

usage: python dr4_light_test.py orbits_csv stars_csv out_csv source_id [...]
  orbits_csv: cached nss_two_body_orbit rows (period, eccentricity, arg_periastron, t_periastron, inclination,
              semi_major_axis[_error], parallax[_error]); stars_csv: m1, m1_lower, m1_upper, phot_g_mean_mag, ag.
"""
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from dr4_epoch import fetch_rvs
from dr4_masses import fit_K

AU_KM = 1.495978707e8
# main-sequence mass (Msun) -> absolute V (Mamajek 2022 table), used as M_G
MS_MASS = np.array([0.08, 0.2, 0.4, 0.57, 0.7, 0.88, 0.98, 1.1, 1.3, 1.6, 1.9, 2.2, 2.3, 2.8, 3.4, 3.8, 4.3, 4.9, 6.2,
                    8.4, 11.0, 17.5, 30.0])
MS_MV = np.array([19.0, 13.0, 10.5, 8.9, 7.3, 5.9, 5.0, 4.2, 3.4, 2.6, 2.0, 1.4, 1.1, 0.5, -0.2, -0.4, -0.9, -1.1, -1.6,
                  -2.5, -3.2, -4.1, -5.2])


def ms_MG(m):
    return np.interp(np.log10(np.clip(m, 0.08, 30)), np.log10(MS_MASS), MS_MV)


def main(orbits, stars, out, ids, nmc=3000, seed=2):
    rng = np.random.default_rng(seed)
    o = pd.read_csv(orbits)
    o = o[o.solution_type.isin(["Orbital", "AstroSpectroSB1", "OrbitalPoorlyConstrained"])]
    o = o.rename(columns={"parallax": "parallax_o", "parallax_error": "parallax_error_o"}).drop_duplicates("source_id").set_index("source_id")
    st = pd.read_csv(stars).drop_duplicates("source_id").set_index("source_id")
    ep = fetch_rvs(ids)
    rows = []
    for sid in ids:
        if sid not in o.index or sid not in st.index:
            continue
        r, s = o.loc[sid], st.loc[sid]
        e_ = ep[ep.source_id == sid]
        try:
            K, sK, red, n = fit_K(r, e_)
        except Exception:  # noqa: BLE001
            continue
        P, e = r.period, r.eccentricity
        ierr = r.inclination_error if "inclination_error" in r and np.isfinite(r.get("inclination_error", np.nan)) else 5.0
        Ks = np.abs(rng.normal(K, sK, nmc))
        sini = np.clip(np.abs(np.sin(np.radians(rng.normal(r.inclination, ierr, nmc)))), 0.05, 1)
        a0 = rng.normal(r.semi_major_axis, r.semi_major_axis_error, nmc)
        plx = np.clip(rng.normal(r.parallax_o, r.parallax_error_o, nmc), 1e-3, None)
        lo = s.m1_lower if np.isfinite(s.m1_lower) else 0.8 * s.m1
        hi = s.m1_upper if np.isfinite(s.m1_upper) else 1.2 * s.m1
        m1 = np.clip(rng.normal(s.m1, max(0.05, (hi - lo) / 2), nmc), 0.1, None)
        f = 1.0361e-7 * (1 - e ** 2) ** 1.5 * Ks ** 3 * P / sini ** 3
        m2 = np.array([brentq(lambda x: x ** 3 / (a + x) ** 2 - b, 1e-4, 1e4) for a, b in zip(m1, f)])
        B = m2 / (m1 + m2)
        a1_mas = Ks * P * 86400 * np.sqrt(1 - e ** 2) / (2 * np.pi * sini) / AU_KM * plx
        beta = B * (1 - a0 / a1_mas)
        # light predictions
        ag = s.ag if np.isfinite(s.ag) else 0.0
        MG_tot = s.phot_g_mean_mag + 5 * np.log10(plx) - 10 - ag
        L_tot = 10 ** (-0.4 * MG_tot)
        L1 = L_tot * (1 - np.clip(beta, 0, 0.99))
        L2_single = 10 ** (-0.4 * ms_MG(m2))
        L2_pair = 2 * 10 ** (-0.4 * ms_MG(m2 / 2))
        beta_single = L2_single / (L1 + L2_single)
        beta_pair = L2_pair / (L1 + L2_pair)
        q = lambda x, p: float(np.nanpercentile(x, p))
        rows.append(dict(source_id=sid, n_rv=n, P=P, K=K, K_err=sK, M2_16=q(m2, 16), M2_50=q(m2, 50), M2_84=q(m2, 84),
                         beta_obs_50=q(beta, 50), beta_obs_84=q(beta, 84), beta_obs_97=q(beta, 97.7),
                         beta_MS_single_50=q(beta_single, 50), beta_MS_pair_50=q(beta_pair, 50),
                         MG_primary=q(-2.5 * np.log10(L1), 50),
                         P_dark_vs_single=float(np.mean(beta < beta_single)), P_dark_vs_pair=float(np.mean(beta < beta_pair))))
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], [int(x) for x in sys.argv[4:]])
