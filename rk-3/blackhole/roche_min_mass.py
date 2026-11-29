"""Period-free minimum companion masses for Gaia DR3 RV-variable stars without an orbital solution.

For a star of mass M1 and radius R1 whose radial velocity varies by at least A = rv_amplitude_robust
(peak-to-peak of the epoch RVs, so K >= A/2), the companion mass M2 must satisfy, for some period P:
    K(P, M2) = (2 pi G / P)^(1/3) M2 sin i / (M1+M2)^(2/3) >= A/2,
and the orbit must be wide enough for the star to fit inside its Roche lobe (Eggleton 1983):
    R1 <= a * 0.49 q^(2/3) / (0.6 q^(2/3) + ln(1 + q^(1/3))),  q = M1/M2.
K is largest at the shortest allowed period and sin i = 1, so the smallest M2 for which K_max(M2) >= A/2 is a
strict lower limit on the companion mass that needs no period.  Large stars (giants) cannot have short periods,
so a large RV amplitude on a giant requires a massive companion.  Dark-companion candidates are those whose M2_min
exceeds both 2.5-3 M_sun and the primary mass (a luminous companion that massive would usually dominate the light).
Pulsating variables (Cepheids, RR Lyrae, long-period variables, delta Scuti) are removed using Gaia's own variability
classification, since their line profiles, not orbits, change the RVs.
Usage: python roche_min_mass.py RVVAR_CSV OUT_CSV"""
import io, os, sys, time
import numpy as np
import pandas as pd
import requests
from scipy.optimize import brentq

URL = os.environ.get("GAIA_TAP", "https://gaia.ari.uni-heidelberg.de/tap/sync")
REL = os.environ.get("GAIA_REL", "gaiadr3")
G = 6.674e-11; MSUN = 1.989e30; RSUN = 6.957e8


def tap(q):
    for attempt in range(6):
        try:
            r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=1000000, QUERY=q), timeout=280)
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except Exception as exc:
            print("retry", attempt, repr(exc)[:100], flush=True); time.sleep(15 * (attempt + 1))
    raise RuntimeError("TAP failed")


def roche_frac(q):          # R_L / a for the star with mass ratio q = M_star / M_other
    q23 = q ** (2 / 3)
    return 0.49 * q23 / (0.6 * q23 + np.log(1 + q ** (1 / 3)))


def kmax(m1, r1, m2):       # km/s, sin i = 1, shortest period allowed by Roche-lobe filling of the primary
    a = r1 * RSUN / roche_frac(m1 / m2)
    P = 2 * np.pi * np.sqrt(a ** 3 / (G * (m1 + m2) * MSUN))
    return (2 * np.pi * G / P) ** (1 / 3) * m2 * MSUN / ((m1 + m2) * MSUN) ** (2 / 3) / 1e3


def m2min(m1, r1, k):
    f = lambda m2: kmax(m1, r1, m2) - k
    if f(1e3) < 0:
        return np.inf
    if f(1e-3) > 0:
        return 0.0
    return brentq(f, 1e-3, 1e3)


d = pd.read_csv(sys.argv[1])
d = d[(d.non_single_star == 0) & (d.rv_chisq_pvalue < 1e-6) & (d.rv_renormalised_gof > 4) & (d.parallax_over_error > 5)].copy()
print("RV-variable stars without NSS solution, clean:", len(d), flush=True)
ids = d.source_id.astype(np.int64).tolist(); ap, vc = [], []
for i in range(0, len(ids), 500):
    s = ",".join(map(str, ids[i:i + 500]))
    ap.append(tap(f"SELECT source_id, radius_flame, mass_flame, lum_flame, teff_gspphot, logg_gspphot, radius_gspphot "
                  f"FROM {REL}.astrophysical_parameters WHERE source_id IN ({s})"))
    vc.append(tap(f"SELECT source_id, best_class_name, best_class_score FROM {REL}.vari_classifier_result WHERE source_id IN ({s})"))
d = d.merge(pd.concat(ap), on="source_id", how="left").merge(pd.concat(vc), on="source_id", how="left")
d["MG"] = d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100)
puls = d.best_class_name.fillna("").str.contains("CEP|RR|LPV|DSCT|GDOR|SOLAR_LIKE|BCEP|SPB|RS|YSO|ACV|S_PH|MIRA|SR")
d["pulsator_or_active"] = puls
# radius: FLAME, else GSP-Phot; mass: FLAME, else 1 M_sun (a low mass makes M2_min conservative only if R is right)
d["R1"] = d.radius_flame.fillna(d.radius_gspphot)
d["M1"] = d.mass_flame.fillna(1.0)
ok = d.R1.notna()
d.loc[ok, "M2_min"] = [m2min(m, r, a / 2) for m, r, a in zip(d.M1[ok], d.R1[ok], d.rv_amplitude_robust[ok])]
d.to_csv(sys.argv[2], index=False)
c = d[ok & ~puls]
print("with radius:", int(ok.sum()), "| non-pulsating:", len(c))
for thr in (1, 2, 3, 5):
    print(f"M2_min > {thr} M_sun:", int((c.M2_min > thr).sum()), "| and > M1:", int(((c.M2_min > thr) & (c.M2_min > c.M1)).sum()))
cols = ["source_id", "phot_g_mean_mag", "MG", "bp_rp", "teff_gspphot", "R1", "M1", "rv_amplitude_robust", "rv_nb_transits",
        "ruwe", "best_class_name", "M2_min"]
print(c.sort_values("M2_min", ascending=False)[cols].head(40).round(2).to_string(index=False))
