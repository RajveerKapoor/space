"""Screen Gaia DR3 two-body orbits for companions too massive and too faint to be ordinary stars.

Astrometric orbits: photocentre semi-major axis a0 from the Thiele-Innes elements; if the companion is
dark the photocentre follows the luminous star, so f = (a0/parallax)^3 / P_yr^2 = M2^3 / (M1+M2)^2.
A luminous companion moves the photocentre less, so a luminous pair can only *lower* this f.
SB1 orbits: f = 1.0361e-7 (1-e^2)^1.5 K^3 P  [M_sun; K km/s, P d] gives a minimum M2 (sin i = 1).
M1 is a rough main-sequence mass from the absolute G magnitude; red, luminous stars are flagged as giants.
Usage: python dark_companions.py GAIA_DIR OUT_DIR
"""
import io, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.optimize import brentq

import os
# GAIA_TAP / GAIA_REL let the same screen run on Gaia DR4 (released 2026-12-02) once a TAP service hosts it
URL = os.environ.get("GAIA_TAP", "https://gaia.ari.uni-heidelberg.de/tap/sync")
REL = os.environ.get("GAIA_REL", "gaiadr3")
KNOWN = {4373465352415301632: "Gaia BH1", 5870569352746779008: "Gaia BH2"}
MG_TAB = np.array([-1, 0.5, 1.5, 2.5, 3.5, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0])
M_TAB = np.array([3.0, 2.3, 1.9, 1.55, 1.25, 1.05, 0.95, 0.88, 0.80, 0.73, 0.67, 0.62, 0.58, 0.53, 0.48, 0.40, 0.30, 0.22, 0.16, 0.12, 0.10])


def tap(q):
    for attempt in range(5):
        try:
            r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=2000000, QUERY=q), timeout=240)
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as exc:
            print("retry", attempt, repr(exc)[:100], flush=True); time.sleep(10 * (attempt + 1))
    raise RuntimeError("TAP failed")


def solve_m2(fm, m1):
    if not (np.isfinite(fm) and fm > 0 and np.isfinite(m1)):
        return np.nan
    return brentq(lambda m2: m2**3 / (m1 + m2) ** 2 - fm, 1e-5, 1e15)


gdir, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(gdir / "nss_orbits_raw.csv")
A, B, F, G = (d[c] for c in ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes"))
u = (A**2 + B**2 + F**2 + G**2) / 2; v = A * G - B * F
d["a0_mas"] = np.sqrt(u + np.sqrt(np.clip(u**2 - v**2, 0, None)))
d["fm_astro"] = (d.a0_mas / d.nss_parallax) ** 3 / (d.period / 365.25) ** 2
e = d.eccentricity.fillna(0)
d["fm_sb1"] = 1.0361e-7 * (1 - e**2) ** 1.5 * d.semi_amplitude_primary**3 * d.period
d["fm"] = d.fm_astro.where(d.fm_astro.notna(), d.fm_sb1)
print("orbits", len(d), "| fm > 0.4:", int((d.fm > 0.4).sum()), "| fm > 1:", int((d.fm > 1).sum()), flush=True)
pre = d[d.fm > 0.4].copy()
ids = pre.source_id.astype(np.int64).tolist(); phot = []
for i in range(0, len(ids), 400):
    phot.append(tap("SELECT source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, "
                    f"radial_velocity, rv_amplitude_robust, rv_nb_transits, l, b FROM {REL}.gaia_source WHERE source_id IN ("
                    + ",".join(map(str, ids[i:i + 400])) + ")"))
pre = pre.merge(pd.concat(phot), on="source_id", how="left")
plx = pre.nss_parallax.where(pre.nss_parallax.notna(), pre.parallax)
pre["MG"] = pre.phot_g_mean_mag + 5 * np.log10(np.clip(plx, 1e-3, None) / 100.0)
pre["M1"] = np.interp(pre.MG, MG_TAB, M_TAB)
pre["giant_like"] = (pre.bp_rp > 0.9) & (pre.MG < 3.5)
pre["M2"] = [solve_m2(f, m) for f, m in zip(pre.fm, pre.M1)]
pre["plx_over_err"] = plx / pre.nss_parallax_error.where(pre.nss_parallax_error.notna(), pre.parallax_error)
pre["a0_over_err"] = pre.significance
pre["known"] = pre.source_id.map(KNOWN).fillna("")
pre.to_csv(out / "massive_companion_preselection.csv", index=False)
c = pre[(pre.M2 > 2.5) & (pre.M2 > pre.M1)]
print("M2 > 2.5 Msun and heavier than the visible star:", len(c)); print(c.nss_solution_type.value_counts())
c.sort_values("M2", ascending=False).to_csv(out / "dark_companion_candidates.csv", index=False)
