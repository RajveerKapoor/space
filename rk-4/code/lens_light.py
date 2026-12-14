"""Lens-light (luminous main-sequence lens) test on the joint posterior of a candidate_audit run.

For every photometric posterior draw the astrometric fit and the joint weight are recomputed exactly as in
candidate_audit.py; theta_E is drawn from the theta_E >= 0 truncated normal. Then
  pi_rel = theta_E pi_E,  pi_L = pi_rel + pi_S,  D_L = 1/pi_L,
  G_lens(MS) = M_G(M) + 5 log10(100 D_L/kpc) + A_L,  with A_L = A_G,max (all the dust in front of the lens:
  the faintest the lens can be, so the test is conservative),
and a main-sequence lens is allowed only if its flux does not exceed the blend flux (1 - f_s,G) F_base of that draw.
With AG_FIELD=<csv of Gaia DR3 field stars around the event> the extinction in front of the lens is instead the
AG_PCT-th percentile (default 84) of the GSP-Phot A_G of field stars within 15% of D_L (distance from the parallax
where parallax/error > 5, otherwise distance_gspphot), capped at A_G,max.
M_G(M) is a dwarf sequence (Pecaut & Mamajek 2013, V-band converted to G) made 0.3 mag fainter (ZAMS side).

usage: python lens_light.py rundir source_id branch A_Gmax piS_mean piS_sd [ztf.csv ...]
"""
import json
import os
import sys

import numpy as np
from scipy import stats

import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U

MS_MASS = np.array([0.08, 0.2, 0.4, 0.5, 0.57, 0.69, 0.78, 0.88, 0.94, 1.0, 1.1, 1.2, 1.33, 1.45, 1.59, 1.86, 2.3, 3.0,
                    4.0, 6.0, 10.0])
MS_MG = np.array([15.5, 11.6, 9.6, 8.9, 8.2, 6.8, 6.2, 5.7, 5.3, 4.7, 4.3, 3.9, 3.3, 2.9, 2.5, 2.0, 1.1, 0.1, -0.6,
                  -1.6, -2.7]) + 0.3


def field_extinction(path, pct):
    """Percentile of field-star A_G versus distance (kpc), on a grid, for the line of sight of the event."""
    import pandas as pd
    f = pd.read_csv(path)
    good = (f.parallax / f.parallax_error > 5) & (f.ruwe < 1.4)
    d = np.where(good, 1.0 / f.parallax.clip(lower=1e-3), f.distance_gspphot / 1000.0)
    ag = f.ag_gspphot.values
    ok = np.isfinite(d) & np.isfinite(ag)
    d, ag = d[ok], ag[ok]
    grid = np.arange(0.2, 8.0, 0.05)
    prof = np.array([np.percentile(ag[np.abs(d - x) < 0.15 * x], pct) if (np.abs(d - x) < 0.15 * x).sum() >= 10
                     else np.nan for x in grid])
    ok = np.isfinite(prof)
    return grid[ok], np.maximum.accumulate(prof[ok])


def main(rundir, sid, br, agmax, pis_m, pis_s, ztf):
    ml = C.ml_table()
    row = ml.loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s = json.load(open(os.path.join(rundir, f"{sid}.json")))
    t0par = s[br]["phot"].get("t0par", row.t0par if np.isfinite(row.t0par) else row.paczynski2_tmax)
    sets = [J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    for z in ztf:
        sets += J.load_ztf(z, ra, dec, t0par)
    sign = 1 if br == "p" else -1
    M = CA.Model(sets, sign)
    b = M.fit(row.paczynski2_tmax, max(row.paczynski2_te, 5))
    J.rescale_and_clip(sets, b.x)
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = CA.E.wls(CA.E.design(a), a["w"], e_ast)
    if os.environ.get("CALIB"):
        CA.E.ERR_K = CA.E.calib_k(a["g_mag"])
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * CA.E.ERR_K
    ch = np.load(os.path.join(rundir, f"{sid}_chain_{br}.npy"))
    fsG = np.array([(lambda c: c[0] / (c[0] + c[1]))(sets[0].resid_full(p)[1]) for p in ch])
    fsG_map = min(s[br]["phot"]["fsG_map"], 1.0)
    th, sth, chi_a = map(np.array, zip(*[CA.astro_fit(a, geo, p, fsG_map, e_res) for p in ch]))
    logw = -0.5 * chi_a + np.log(sth) + stats.norm.logcdf(th / sth)
    w = np.exp(logw - logw.max())
    w /= w.sum()
    rng = np.random.default_rng(11)
    idx = rng.choice(len(ch), 20000, p=w)
    lo = stats.norm.cdf(-th[idx] / sth[idx])
    uu = lo + rng.uniform(0, 1, len(idx)) * (1 - lo)
    thj = th[idx] + sth[idx] * stats.norm.ppf(np.clip(uu, 1e-12, 1 - 1e-12))
    pie = np.hypot(ch[idx, 3], ch[idx, 4])
    mass = thj / (U.KAPPA * pie)
    pis = np.clip(rng.normal(pis_m, pis_s, len(idx)), 0.02, None)
    pil = thj * pie + pis
    dl = 1.0 / pil  # kpc
    g_base = -2.5 * np.log10(np.median(ph["f"][np.argsort(np.abs(ph["t"] - ch[:, 0].mean()))[-20:]])) + 25.6874
    # baseline: Gaia's own fit
    g_base = row.paczynski2_g0
    fb = np.clip(1 - fsG[idx], 0, None)
    g_blend = np.where(fb > 0, g_base - 2.5 * np.log10(np.maximum(fb, 1e-6)), 99.0)
    a_l = np.full(len(dl), agmax)
    if os.environ.get("AG_FIELD"):
        gx, gy = field_extinction(os.environ["AG_FIELD"], float(os.environ.get("AG_PCT", "84")))
        a_l = np.minimum(np.interp(dl, gx, gy), agmax)
    mg = np.interp(mass, MS_MASS, MS_MG)
    g_lens = mg + 5 * np.log10(100 * dl) + a_l
    allowed = g_lens >= g_blend
    # an unresolved equal-mass binary of two main-sequence stars (much fainter than one star of the total mass)
    g_bin = np.interp(mass / 2, MS_MASS, MS_MG) - 2.5 * np.log10(2) + 5 * np.log10(100 * dl) + a_l
    allowed_bin = g_bin >= g_blend
    q = lambda x: np.round(np.percentile(x, [2.3, 16, 50, 84, 97.7]), 3).tolist()
    out = dict(source_id=sid, branch=br, A_Gmax=agmax, A_L=q(a_l), AG_FIELD=os.environ.get("AG_FIELD"),
               AG_PCT=os.environ.get("AG_PCT", "84") if os.environ.get("AG_FIELD") else None, piS=[pis_m, pis_s], G_base=float(g_base),
               fsG=q(fsG[idx]), G_blend=q(g_blend[g_blend < 90]) if (g_blend < 90).any() else None,
               thetaE=q(thj), piE=q(pie), M=q(mass), D_L_kpc=q(dl), G_lens_if_MS=q(g_lens),
               P_MS_allowed=float(allowed.mean()), M_MS_allowed=q(mass[allowed]) if allowed.any() else None,
               P_dark_and_M_gt_1p2=float(np.mean(~allowed & (mass > 1.2))),
               P_dark_and_M_gt_2=float(np.mean(~allowed & (mass > 2))),
               P_dark_and_M_gt_3=float(np.mean(~allowed & (mass > 3))),
               P_M_gt_3=float(np.mean(mass > 3)), P_M_gt_1p4=float(np.mean(mass > 1.4)),
               P_dark_and_M_gt_1p4=float(np.mean(~allowed & (mass > 1.4))),
               P_MSbinary_allowed=float(allowed_bin.mean()),
               P_dark_vs_MS_and_MSbinary_and_M_gt_1p4=float(np.mean(~allowed & ~allowed_bin & (mass > 1.4))),
               ess=float(1 / (w ** 2).sum()))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(rundir, f"{sid}_lenslight_{br}{os.environ.get('OUT_TAG', '')}.json"), "w"), indent=1)


if __name__ == "__main__":
    v = sys.argv[1:]
    main(v[0], int(v[1]), v[2], float(v[3]), float(v[4]), float(v[5]), v[6:])
