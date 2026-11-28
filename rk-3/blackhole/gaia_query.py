"""Download every Gaia DR3 astrometric (Orbital, AstroSpectroSB1, OrbitalTargetedSearch*) and
spectroscopic SB1 two-body orbit, joined with basic photometry, from the ESA Gaia archive TAP service."""
import sys, time
from astroquery.utils.tap.core import TapPlus

out = sys.argv[1]
tap = TapPlus(url="https://gea.esac.esa.int/tap-server/tap")
q = """
SELECT n.source_id, n.nss_solution_type, n.period, n.period_error, n.eccentricity, n.eccentricity_error,
       n.a_thiele_innes, n.a_thiele_innes_error, n.b_thiele_innes, n.b_thiele_innes_error,
       n.f_thiele_innes, n.f_thiele_innes_error, n.g_thiele_innes, n.g_thiele_innes_error,
       n.semi_amplitude_primary, n.semi_amplitude_primary_error, n.parallax AS nss_parallax,
       n.parallax_error AS nss_parallax_error, n.significance, n.goodness_of_fit, n.efficiency, n.flags,
       n.mass_ratio,
       g.ra, g.dec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.radial_velocity,
       g.rv_amplitude_robust, g.l, g.b
FROM gaiadr3.nss_two_body_orbit AS n
JOIN gaiadr3.gaia_source AS g ON g.source_id = n.source_id
"""
t0 = time.time()
job = tap.launch_job_async(q, dump_to_file=True, output_file=out, output_format="csv")
print("done", time.time() - t0)
