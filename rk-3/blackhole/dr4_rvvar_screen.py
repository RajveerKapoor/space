"""Track B screen: Roche-limited minimum companion masses for DR4 bright RV variables.

Input: results/blackhole/dr4/rvvar_bright.csv (dr4_rvvar.py). Keeps single-lined, 3,800-7,000 K (template), narrow-lined (vbroad < 30 km/s), emission-free,
photometrically quiet (G_RVS amplitude < 0.15 mag) stars with < 20 % deblended transits. (In DR4 113,154 of the
114,711 stars have at least one deblended transit, so DR3's 'none deblended' cut would remove nearly everything.) The semi-amplitude is estimated
from the robust RV scatter, K_est = sqrt(2 (sigma_RV^2 - <err>^2)) (exact for a circular orbit with even phase
sampling; unlike the max-min amplitude it is not driven by one outlier). With the primary's radius from the RV
template gravity and an assumed m1, M2_min is the smallest companion that can produce K_est at the shortest period
the primary's Roche lobe allows (sin i = 1). The period-free argument is the one of LOG.md section 47.

usage: python dr4_rvvar_screen.py out_csv [m1]
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

G = 6.674e-11
MSUN = 1.989e30
RSUN = 6.957e8
HERE = os.path.dirname(os.path.abspath(__file__))


def roche_frac(q):  # R_L / a for the star with mass ratio q = M_star / M_other (Eggleton 1983)
    q23 = q ** (2 / 3)
    return 0.49 * q23 / (0.6 * q23 + np.log(1 + q ** (1 / 3)))


def kmax(m1, r1, m2):  # km/s at sin i = 1 and the shortest Roche-allowed period
    a = r1 * RSUN / roche_frac(m1 / m2)
    P = 2 * np.pi * np.sqrt(a ** 3 / (G * (m1 + m2) * MSUN))
    return (2 * np.pi * G / P) ** (1 / 3) * m2 * MSUN / ((m1 + m2) * MSUN) ** (2 / 3) / 1e3


def m2min(m1, r1, k):
    f = lambda m2: kmax(m1, r1, m2) - k
    if f(1e3) < 0:
        return np.inf
    if f(1e-3) > 0:
        return 0.0
    return brentq(f, 1e-3, 1e3)


def main(out, m1=1.0):
    d = pd.read_csv(os.path.join(HERE, "..", "results", "blackhole", "dr4", "rvvar_bright.csv"))
    d["K_est"] = np.sqrt(2 * np.clip(d.rv_std_dev_robust ** 2 - d.rv_mean_of_errors_robust ** 2, 0, None))
    zero_or_nan = lambda s: (s == 0) | s.isna()
    c = d[(d.rv_template_teff <= 7000) & ((d.vbroad < 30) | d.vbroad.isna())
          & zero_or_nan(d.fraction_double_lined) & zero_or_nan(d.fraction_emission_lines)
          & ((d.rv_nb_deblended_transits.fillna(0) / d.rv_nb_stat_transits_robust) < 0.2)
          & (d.rv_assumed_sb2 != 1)
          # pulsators: Mira-like RVS-band amplitudes and very cool templates wreck RVS velocities
          & (d.rv_template_teff >= 3800)
          & ((d.grvs_mag_amplitude_robust < 0.15) | d.grvs_mag_amplitude_robust.isna())].copy()
    c["R1"] = np.sqrt(G * m1 * MSUN / (10 ** c.rv_template_logg / 100)) / RSUN
    c["M2min"] = [m2min(m1, r, k) for r, k in zip(c.R1, c.K_est)]
    c.to_csv(out, index=False)
    print(len(d), "bright RV variables;", len(c), "clean")
    for t in (1, 2, 3, 5):
        print(f"  M2min(m1={m1}) > {t}: {(c.M2min > t).sum()}")


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
