"""Robustness of DR4 dark-companion masses to the primary-mass assumption.

For RV-confirmed astrometric orbits, recompute M2 from the DR4 RV semi-amplitude and astrometric inclination for
  (i) Gaia's m1, (ii) m1 = 0.9 Msun (the lightest star that can be a giant in a Hubble time), (iii) m1 -> 0,
and repeat the luminous-companion test (dr4_light_test logic) for m1 = 0.9. A black-hole claim that survives giant
mass uncertainties needs M2(m1 = 0.9) > 3 Msun and beta_obs below a main-sequence companion of that mass.

usage: python dr4_lowm1.py orbits_csv stars_csv out_csv source_id [...]
"""
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from dr4_epoch import fetch_rvs
from dr4_light_test import AU_KM, ms_MG
from dr4_masses import fit_K


def m2of(f, m1):
    return brentq(lambda x: x ** 3 / (m1 + x) ** 2 - f, 1e-4, 1e4)


def main(orbits, stars, out, ids, nmc=2000, seed=3):
    rng = np.random.default_rng(seed)
    o = pd.read_csv(orbits)
    o = o[o.solution_type.isin(["Orbital", "AstroSpectroSB1", "OrbitalPoorlyConstrained"])]
    o = o.rename(columns={"parallax": "parallax_o", "parallax_error": "parallax_error_o"}).drop_duplicates("source_id").set_index("source_id")
    st = pd.read_csv(stars).drop_duplicates("source_id").set_index("source_id")
    ep = fetch_rvs(ids)
    rows = []
    for sid in ids:
        r, s = o.loc[sid], st.loc[sid]
        K, sK, red, n = fit_K(r, ep[ep.source_id == sid])
        P, e = r.period, r.eccentricity
        Ks = np.abs(rng.normal(K, sK, nmc))
        sini = np.clip(np.abs(np.sin(np.radians(rng.normal(r.inclination, 5.0, nmc)))), 0.05, 1)
        a0 = rng.normal(r.semi_major_axis, r.semi_major_axis_error, nmc)
        plx = np.clip(rng.normal(r.parallax_o, r.parallax_error_o, nmc), 1e-3, None)
        f = 1.0361e-7 * (1 - e ** 2) ** 1.5 * Ks ** 3 * P / sini ** 3
        res = dict(source_id=sid, P=P, K=abs(K), fM_over_sin3i=float(np.median(f)), m1_gaia=s.m1)
        for lab, m1 in (("gaia", s.m1), ("0.9", 0.9)):
            m2 = np.array([m2of(x, m1) for x in f])
            B = m2 / (m1 + m2)
            a1_mas = Ks * P * 86400 * np.sqrt(1 - e ** 2) / (2 * np.pi * sini) / AU_KM * plx
            beta = B * (1 - a0 / a1_mas)
            ag = s.ag if np.isfinite(s.ag) else 0.0
            L1 = 10 ** (-0.4 * (s.phot_g_mean_mag + 5 * np.log10(plx) - 10 - ag)) * (1 - np.clip(beta, 0, 0.99))
            Ls, Lp = 10 ** (-0.4 * ms_MG(m2)), 2 * 10 ** (-0.4 * ms_MG(m2 / 2))
            res.update({f"M2_{lab}_16": np.percentile(m2, 16), f"M2_{lab}_50": np.median(m2),
                        f"beta_obs_{lab}_84": np.percentile(beta, 84),
                        f"beta_single_{lab}": np.median(Ls / (L1 + Ls)), f"beta_pair_{lab}": np.median(Lp / (L1 + Lp)),
                        f"Pdark_pair_{lab}": float(np.mean(beta < Lp / (L1 + Lp)))})
        res["M2_floor_50"] = float(np.median(f))
        rows.append(res)
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    cols = ["source_id", "P", "K", "m1_gaia", "M2_gaia_50", "M2_0.9_16", "M2_0.9_50", "M2_floor_50",
            "beta_obs_0.9_84", "beta_single_0.9", "beta_pair_0.9", "Pdark_pair_0.9"]
    print(d.sort_values("M2_0.9_50", ascending=False)[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], [int(x) for x in sys.argv[4:]])
