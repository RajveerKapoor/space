"""Gaia DR3 stars with large epoch-RV variability (rv_amplitude_robust) - the population that may hold dark
companions but has no published orbit.  Short synchronous queries over source_id slices on the ARI mirror (long
queries are cut by the network proxy).  Usage: python rv_variables.py OUT_CSV [MIN_AMP_KMS]"""
import io, os, sys, time
import numpy as np
import pandas as pd
import requests

URL = os.environ.get("GAIA_TAP", "https://gaia.ari.uni-heidelberg.de/tap/sync")
REL = os.environ.get("GAIA_REL", "gaiadr3")
amp = float(sys.argv[2]) if len(sys.argv) > 2 else 80.0
COLS = ("source_id, ra, dec, l, b, parallax, parallax_over_error, phot_g_mean_mag, bp_rp, ruwe, radial_velocity, "
        "radial_velocity_error, rv_nb_transits, rv_amplitude_robust, rv_chisq_pvalue, rv_renormalised_gof, "
        "rv_template_teff, rv_template_logg, phot_variable_flag, non_single_star")


def tap(q):
    for attempt in range(6):
        try:
            r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=1000000, QUERY=q), timeout=280)
            r.raise_for_status()
            if r.text.lstrip().startswith("<"):
                raise RuntimeError(r.text[:200])
            return pd.read_csv(io.StringIO(r.text))
        except Exception as exc:
            print("retry", attempt, repr(exc)[:120], flush=True); time.sleep(15 * (attempt + 1))
    return None


edges = np.linspace(0, 6.92e18, 301).astype(np.int64)
parts, failed = [], []
for a, b in zip(edges[:-1], edges[1:]):
    d = tap(f"SELECT {COLS} FROM {REL}.gaia_source WHERE source_id >= {a} AND source_id < {b} "
            f"AND rv_amplitude_robust > {amp} AND rv_nb_transits >= 8")
    if d is None:
        failed.append((a, b)); continue
    parts.append(d); print(a, len(d), flush=True)
out = pd.concat(parts, ignore_index=True)
out.to_csv(sys.argv[1], index=False)
print("done", len(out), "rows; failed slices", failed, flush=True)
