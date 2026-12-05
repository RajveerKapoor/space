"""For astrometric dark-companion candidates, convert Thiele-Innes elements to inclination and predict the
primary's RV semi-amplitude for a dark companion, K1 = 2 pi a1 sin i / (P sqrt(1-e^2)) with a1 = a0/parallax.
Compare 2 K1 (the full RV range of the orbit) with Gaia's rv_amplitude_robust (max - min of the epoch RVs).
Usage: python rv_consistency.py dark_companion_candidates.csv OUT.csv"""
import sys
import numpy as np
import pandas as pd

c = pd.read_csv(sys.argv[1])
c = c[c.nss_solution_type != "SB1"].copy()
A, B, F, G = (c[k] for k in ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes"))
c["cos_i"] = (A * G - B * F) / c.a0_mas**2
c["incl_deg"] = np.degrees(np.arccos(np.clip(np.abs(c.cos_i), 0, 1)))
a1 = c.a0_mas / c.nss_parallax
e = c.eccentricity.fillna(0)
c["K1_pred_kms"] = 10879.0 * a1 * np.sin(np.radians(c.incl_deg)) / (c.period * np.sqrt(1 - e**2))
c["rv_range_pred_kms"] = 2 * c.K1_pred_kms
c["rv_range_ratio"] = c.rv_amplitude_robust / c.rv_range_pred_kms
c["a0_rel_err"] = np.nan
c["dist_pc"] = 1000 / c.nss_parallax
cols = ["source_id", "known", "nss_solution_type", "period", "eccentricity", "a0_mas", "nss_parallax", "dist_pc", "plx_over_err",
        "significance", "goodness_of_fit", "ruwe", "phot_g_mean_mag", "MG", "bp_rp", "M1", "M2", "incl_deg",
        "K1_pred_kms", "rv_range_pred_kms", "rv_amplitude_robust", "rv_nb_transits", "rv_range_ratio"]
c[cols].sort_values("M2", ascending=False).to_csv(sys.argv[2], index=False)
q = c[(c.significance > 10) & (c.plx_over_err > 20) & (c.M2 < 100)]
pd.set_option("display.width", 250)
print(q[cols].sort_values("M2", ascending=False).to_string(index=False))
