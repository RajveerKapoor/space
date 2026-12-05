"""Acceleration channel, step 1: DR4 astrometric acceleration solutions with large physical accelerations.

For a star accelerated by an unseen companion with orbital period P >= P_min (no orbit could be fitted over the
~5.5-yr baseline), Kepler's third law gives M2 / (M1 + M2)^(2/3) >= a P_min^(4/3) / (4 pi^2) with a in AU/yr^2 and
P in yr. a = |acceleration| (mas/yr^2) / parallax (mas) is a projected (tangential) value, hence also a lower limit.
This pulls solutions with a_tan > 1 AU/yr^2 joined with the star's Gaia properties. The epoch-RV trend (line-of-sight
acceleration) is added later. (Gaia's BH paper names acceleration solutions as unexplored.)
"""
import os

from dr4_tap import query_async

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "blackhole", "dr4", "accel_solutions_gt1AUyr2.csv")
COLS = "SELECT column_name FROM tap_schema.columns WHERE table_name = 'gaiadr4.nss_acceleration_astro'"

if __name__ == "__main__":
    base = "https://gea.esac.esa.int/tap-server/tap/async"
    cols = list(query_async(COLS, base=base, max_wait=3600).column_name)
    print("columns:", " ".join(cols), flush=True)
    ax = "accel_ra" if "accel_ra" in cols else [c for c in cols if "accel" in c and "ra" in c and "error" not in c][0]
    dx = "accel_dec" if "accel_dec" in cols else [c for c in cols if "accel" in c and "dec" in c and "error" not in c][0]
    want = [c for c in cols if c in ("solution_type", "significance", "flags", "parallax", "parallax_error",
                                       ax, dx, ax + "_error", dx + "_error", "deriv_accel_ra", "deriv_accel_dec",
                                       "deriv_accel_ra_error", "deriv_accel_dec_error", "goodness_of_fit", "gof")]
    sel = ", ".join("a." + c for c in want)
    q = (f"SELECT a.source_id, {sel}, g.phot_g_mean_mag, g.bp_rp, g.teff, g.logg, g.ag, g.tentative_parallax_bias, "
         f"g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits, g.ra, g.dec, g.phot_variable_best_class "
         f"FROM gaiadr4.nss_acceleration_astro AS a JOIN gaiadr4.gaia_source AS g ON a.source_id = g.source_id "
         f"WHERE a.parallax > 0 AND SQRT(POWER(a.{ax}, 2) + POWER(a.{dx}, 2)) / a.parallax > 1")
    d = query_async(q, base=base, max_wait=4 * 3600)
    d.to_csv(OUT, index=False)
    print(len(d), "rows ->", OUT)
