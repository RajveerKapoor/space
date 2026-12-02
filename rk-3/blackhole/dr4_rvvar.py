"""Track B of the DR4 black-hole search: large-amplitude RV variables in gaiadr4.all_source_rvs.

Selects bright stars (G_RVS < 12, where single-transit RVS velocities are reliable) whose
robust RV scatter is > 30 km/s and > 6x their mean per-transit error over >= 12 transits.
Writes results/blackhole/dr4/rvvar_bright.csv; later steps join gaia_source / NSS tables,
refit the epoch RVs and compute Roche-limited minimum companion masses.
"""
import os
from dr4_tap import query_async

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "blackhole", "dr4")
Q = """SELECT source_id, grvs_mag, rv_nb_stat_transits_robust, rv_time_duration, rv_amplitude_robust,
 rv_std_dev_robust, rv_mean_of_errors_robust, rv_mean_robust, rv_chisq_pvalue, rv_renormalised_gof,
 rv_template_teff, rv_template_logg, rv_template_fe_h, vbroad, vbroad_std_dev, fraction_double_lined,
 fraction_emission_lines, rv_assumed_sb2, rv_nb_deblended_transits, grvs_mag_amplitude_robust,
 rv_skewness, rv_kurtosis, rv_abbe_value, has_systemic_rv
FROM gaiadr4.all_source_rvs
WHERE grvs_mag < 12 AND rv_nb_stat_transits_robust >= 12 AND rv_std_dev_robust > 30
  AND rv_std_dev_robust > 6*rv_mean_of_errors_robust"""

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    d = query_async(Q, base="https://gea.esac.esa.int/tap-server/tap/async")
    d.to_csv(os.path.join(OUT, "rvvar_bright.csv"), index=False)
    print(len(d), "rows ->", os.path.join(OUT, "rvvar_bright.csv"))
