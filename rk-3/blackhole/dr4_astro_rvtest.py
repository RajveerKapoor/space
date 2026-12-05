"""Track C of the DR4 black-hole search: test dark-companion astrometric orbits with DR4 epoch RVs.

For an astrometric orbit with a dark companion, the photocentre orbit is the primary's orbit,
so a1 = a0 / parallax (AU) and the predicted RV semi-amplitude is
    K1 = 2 pi a1 sin(i) / (P sqrt(1 - e^2)).
Astrometry alone leaves (omega, Omega) -> (omega + 180, Omega + 180) ambiguous, which flips the
sign of the RV curve, so both signs are tested. For each source we compare the chi^2 of
  (0) a constant velocity,
  (1) the astrometric prediction (P, e, omega, T_peri, K1 fixed; gamma free; both signs),
  (2) the same orbit shape with K free (gamma, K free),
and report the fitted K / K1_pred ratio.  A real dark companion gives K/K1_pred ~ 1 and a large
chi^2 drop; "inconsistent with RV" (Gaia's own refutation class) gives K/K1_pred << 1.

usage: python dr4_astro_rvtest.py [--orbits=cached_orbits.csv] out_csv source_id [source_id ...]
"""
import sys

import numpy as np
import pandas as pd

from dr4_epoch import clean, fetch_rvs, rv_model


def test(row, ep):
    c = clean(ep)
    t, v, e = c.obs_time_rv.values, c.radial_velocity.values, c.radial_velocity_error.values
    out = dict(source_id=row.source_id, n_rv=len(c))
    if len(c) < 5:
        return out
    a1 = row.semi_major_axis / row.parallax_o
    K1 = 2 * np.pi * a1 * 1.496e8 * np.sin(np.radians(row.inclination)) / (row.period * 86400 * np.sqrt(1 - row.eccentricity ** 2))
    w = np.radians(row.arg_periastron)
    # DR4 t_periastron is relative to the reference epoch J2017.5 (= 2739.375 d after J2010.0 in Gaia
    # time). Calibrated on Gaia BH2, BH3 and BH12: their published orbits give chi2/N ~ 1 against the
    # epoch RVs with this offset and chi2/N > 80 with J2016.0 or J2010.0.
    tp = row.t_periastron + 2739.375 if np.isfinite(row.t_periastron) else 0.0
    wt = 1 / e ** 2
    vbar = (wt * v).sum() / wt.sum()
    chi0 = (wt * (v - vbar) ** 2).sum()
    shape = rv_model(t, row.period, 1.0, row.eccentricity, w, tp, 0.0)  # unit-K curve
    best = None
    for sgn in (+1, -1):
        s = sgn * shape
        # gamma free with K fixed at K1
        g = (wt * (v - K1 * s)).sum() / wt.sum()
        chi_pred = (wt * (v - g - K1 * s) ** 2).sum()
        # gamma and K free (linear)
        A = np.vstack([np.ones_like(t), s]).T
        coef, *_ = np.linalg.lstsq(A / e[:, None], v / e, rcond=None)
        chi_free = (wt * (v - A @ coef) ** 2).sum()
        if best is None or chi_pred < best[1]:
            best = (sgn, chi_pred, chi_free, coef[1])
    sgn, chi_pred, chi_free, Kfit = best
    out.update(K1_pred=K1, sign=sgn, K_fit=Kfit, K_ratio=Kfit / K1, chi2_const=chi0, chi2_pred=chi_pred,
               chi2_free=chi_free, rv_std=float(np.std(v)), med_err=float(np.median(e)),
               span=float(t.max() - t.min()))
    return out


def load_orbits(ids):
    from dr4_tap import query
    q = ("SELECT source_id, solution_type, period, eccentricity, semi_major_axis, inclination, parallax AS parallax_o, "
         "arg_periastron, t_periastron, significance FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (%s) "
         "AND solution_type IN ('Orbital','AstroSpectroSB1','OrbitalPoorlyConstrained','OrbitalAlternative')"
         % ",".join(map(str, ids)))
    return query(q)


if __name__ == "__main__":
    args = sys.argv[1:]
    local = None
    if args and args[0].startswith("--orbits="):
        local = args.pop(0).split("=", 1)[1]
    outcsv, ids = args[0], [int(x) for x in args[1:]]
    if local:  # cached nss_two_body_orbit rows (parallax column renamed parallax_o)
        m = pd.read_csv(local)
        if "parallax_o" not in m:
            m = m.rename(columns={"parallax": "parallax_o"})
        m = m[m.source_id.isin(ids) & m.solution_type.isin(
            ["Orbital", "AstroSpectroSB1", "OrbitalPoorlyConstrained", "OrbitalAlternative"])]
        m = m.drop_duplicates("source_id")
    else:
        m = load_orbits(ids).drop_duplicates("source_id")
    ep = fetch_rvs(m.source_id)
    res = [test(r, ep[ep.source_id == r.source_id]) for _, r in m.iterrows()]
    r = pd.DataFrame(res)
    r.to_csv(outcsv, index=False)
    pd.set_option("display.width", 250)
    print(r.round(3).to_string(index=False))
