"""Track D of the DR4 black-hole search: ellipsoidal variables with heavy unseen companions.

gaiadr4.vari_compact_companion lists ellipsoidal variables with the "modified minimum mass ratio" (mmmr) of
Gomel et al. (2021): the smallest companion/primary mass ratio that a non-eclipsing, non-luminous companion can have
given the ellipsoidal amplitude. mmmr > 1 means the unseen companion outweighs the visible star.
This pulls all rows with mmmr_one_sigma > 0.5 together with photometry, astrophysics and the DR4 RV summary, so the
heavy ones can be checked with their own epoch RVs (P_orb = period from the table).
"""
import os

from dr4_tap import query_async

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "blackhole", "dr4")
ESA = "https://gea.esac.esa.int/tap-server/tap/async"
Q = """SELECT v.source_id, v.period, v.period_error, v.mod_min_mass_ratio, v.mod_min_mass_ratio_one_sigma,
 v.mod_min_mass_ratio_three_sigma, v.alpha, v.model_mean_g,
 g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error, g.teff, g.logg, g.mh, g.ag,
 g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits, g.vbroad, g.phot_variable_best_class, g.ruwe,
 r.rv_amplitude_robust, r.rv_std_dev_robust, r.rv_mean_of_errors_robust, r.rv_nb_stat_transits_robust,
 r.rv_chisq_pvalue, r.fraction_double_lined, r.grvs_mag
FROM gaiadr4.vari_compact_companion AS v
JOIN gaiadr4.gaia_source AS g ON g.source_id = v.source_id
LEFT JOIN gaiadr4.all_source_rvs AS r ON r.source_id = v.source_id
WHERE v.mod_min_mass_ratio_one_sigma > 0.5"""

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    d = query_async(Q, base=ESA)
    d.to_csv(os.path.join(OUT, "compact_companion_mmmr_gt05.csv"), index=False)
    print(len(d), "rows")
