"""Astrometric consistency test for Gaia SB1 dark-companion candidates.

An SB1 orbit fixes a1 sin i = K P sqrt(1-e^2) / (2 pi).  At the Gaia parallax this is a minimum angular
wobble alpha_min = a1 sin i [AU] * parallax [mas].  If alpha_min is well above Gaia's per-epoch precision
(~0.1-0.3 mas at G = 11-13) and the period is shorter than the ~1,000-day DR3 baseline, the star cannot have
RUWE < 1.4; such solutions are flagged inconsistent.  Also compares the Gaia epoch RV range with 2K.
Usage: python sb1_consistency.py dark_companion_candidates.csv OUT.csv"""
import sys
import numpy as np
import pandas as pd

c = pd.read_csv(sys.argv[1]); s = c[c.nss_solution_type == "SB1"].copy()
e = s.eccentricity.fillna(0)
s["a1sini_au"] = s.semi_amplitude_primary * s.period * 86400 * np.sqrt(1 - e**2) / (2 * np.pi) / 1.496e8
s["alpha_min_mas"] = s.a1sini_au * s.parallax
s["rv_range_ratio"] = s.rv_amplitude_robust / (2 * s.semi_amplitude_primary)
s["dwarf_like"] = (s.MG > 3.5) & (s.bp_rp > 0.5)
s["astrometry_consistent"] = ~((s.alpha_min_mas > 1.0) & (s.ruwe < 1.4) & (s.period < 1000))
s["rv_range_consistent"] = s.rv_range_ratio.between(0.6, 1.4)
s.to_csv(sys.argv[2], index=False)
pd.set_option("display.width", 250)
print("SB1 candidates:", len(s), "| astrometry-consistent:", int(s.astrometry_consistent.sum()),
      "| + RV-range consistent:", int((s.astrometry_consistent & s.rv_range_consistent).sum()),
      "| + dwarf-like primary:", int((s.astrometry_consistent & s.rv_range_consistent & s.dwarf_like).sum()))
cols = ["source_id", "period", "eccentricity", "semi_amplitude_primary", "significance", "fm", "M1", "M2", "MG", "bp_rp",
        "phot_g_mean_mag", "parallax", "ruwe", "alpha_min_mas", "rv_amplitude_robust", "rv_nb_transits", "rv_range_ratio", "dwarf_like"]
print(s[s.astrometry_consistent & s.rv_range_consistent].sort_values("M2", ascending=False)[cols].head(25).to_string(index=False))
