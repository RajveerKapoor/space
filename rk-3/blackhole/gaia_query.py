"""Download Gaia DR3 astrometric and SB1 two-body orbits, then gaia_source photometry for the subset whose
companion could be massive.

The ESA archive TAP endpoint (gea.esac.esa.int/tap-server/tap) returned an HTML landing page on
2026-11-28; an asynchronous job on the ARI Heidelberg mirror stalled, and one long synchronous join was cut
by the network proxy after ~5 min.  This version issues short synchronous queries (source_id slices) to the
ARI mirror.  Usage: python gaia_query.py OUT_DIR
"""
import io, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import requests

import os
# GAIA_TAP / GAIA_REL let the same screen run on Gaia DR4 (released 2026-12-02) once a TAP service hosts it
URL = os.environ.get("GAIA_TAP", "https://gaia.ari.uni-heidelberg.de/tap/sync")
REL = os.environ.get("GAIA_REL", "gaiadr3")
TYPES = "('Orbital','AstroSpectroSB1','OrbitalTargetedSearch','OrbitalTargetedSearchValidated','OrbitalAlternative','OrbitalAlternativeValidated','SB1')"
COLS = ("source_id, nss_solution_type, period, period_error, eccentricity, eccentricity_error, a_thiele_innes, "
        "b_thiele_innes, f_thiele_innes, g_thiele_innes, a_thiele_innes_error, b_thiele_innes_error, "
        "f_thiele_innes_error, g_thiele_innes_error, semi_amplitude_primary, semi_amplitude_primary_error, "
        "parallax AS nss_parallax, parallax_error AS nss_parallax_error, significance, goodness_of_fit, efficiency, flags")


def tap(q):
    for attempt in range(5):
        try:
            r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=2000000, QUERY=q), timeout=240)
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except Exception as exc:
            print("retry", attempt, repr(exc)[:120], flush=True); time.sleep(10 * (attempt + 1))
    raise RuntimeError("TAP failed")


out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
edges = np.linspace(0, 7.0e18, 36).astype(np.int64)
parts = []
for a, b in zip(edges[:-1], edges[1:]):
    d = tap(f"SELECT {COLS} FROM {REL}.nss_two_body_orbit WHERE nss_solution_type IN {TYPES} "
            f"AND source_id >= {a} AND source_id < {b}")
    parts.append(d); print(a, len(d), flush=True)
orb = pd.concat(parts, ignore_index=True)
orb.to_csv(out / "nss_orbits_raw.csv", index=False)
print("orbits", len(orb), orb.nss_solution_type.value_counts().to_dict(), flush=True)
