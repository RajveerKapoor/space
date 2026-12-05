"""Mass-gap search, step 1: every DR4 astrometric orbit with astrometric mass function f_M,a > 0.8 Msun.

Gaia's BH paper kept only f_M,a > 2 Msun. For a ~1-1.5 Msun main-sequence primary, f_M,a = 1-2 corresponds to a dark
companion of ~3-4 Msun, i.e. light black holes in the "mass gap", which that cut removes. Here
f_M,a = (a0 / parallax)^3 / P_yr^2 is computed server-side (uncorrected parallax; the bias correction is applied
locally) and the orbit is joined with the star's Gaia properties.
"""
import os

from dr4_tap import query_async

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "blackhole", "dr4", "astro_orbits_fMa_gt08.csv")
Q = """SELECT o.source_id, o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error,
 o.semi_major_axis, o.semi_major_axis_error, o.parallax AS plx_orb, o.parallax_error AS plx_orb_error,
 o.inclination, o.inclination_error, o.arg_periastron, o.t_periastron, o.significance, o.flags, o.gof,
 o.semi_amplitude_primary, o.astrometric_n_good_obs_al,
 g.phot_g_mean_mag, g.bp_rp, g.teff, g.logg, g.mh, g.ag, g.tentative_parallax_bias, g.radial_velocity,
 g.radial_velocity_error, g.rv_nb_transits, g.vbroad, g.phot_variable_best_class, g.ra, g.dec, g.l, g.b
FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON o.source_id = g.source_id
WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1') AND o.parallax > 0
  AND POWER(o.semi_major_axis / o.parallax, 3) / POWER(o.period / 365.25, 2) > 0.8"""

if __name__ == "__main__":
    for base in ("https://gea.esac.esa.int/tap-server/tap/async", "https://gaia.ari.uni-heidelberg.de/tap/async"):
        try:
            d = query_async(Q, base=base, max_wait=4 * 3600)
            d.to_csv(OUT, index=False)
            print(len(d), "rows ->", OUT)
            break
        except Exception as e:  # noqa: BLE001
            print("failed on", base, str(e)[-300:], flush=True)
