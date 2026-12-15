"""Cosmic-chronometer H0 with the systematic covariance scaled by the MODEL H(z), not the measured H(z)
(referee REVIEW_1, fix 4: Peelle's Pertinent Puzzle).

age_squeeze.py built the Moresco et al. (CCcovariance; Moresco+2020) systematic covariance as
    C_sys,ij = sum_terms  (f_t(z_i) H_obs,i) (f_t(z_j) H_obs,j),
which gives low measured points smaller errors and biases a GLS fit of fully correlated fractional errors low
(Peelle's Pertinent Puzzle; D'Agostini 1994). Here the fractional systematics multiply the model, H_mod,i = H0 E(z_i),
and H0 is iterated to the fixed point (D'Agostini's recipe). E(z) comes from the same free-form DESI DR2 BAO +
Pantheon+ fit as age_squeeze.py, propagated with node samples from the Gaussian (Laplace) approximation.
The diagonal (errHz: stat + metallicity) stays absolute, as in the released recipe. A variant scales it with the
model too (all errors fractional), and the full Gaussian likelihood with the log-det term is shown for reference.
Terms: IMF + SPS(model, without the outlier) [baseline], and + stellar library.

Run from rk-5/code:  python cc_model_cov.py  -> results/cc_model_cov.csv, results/cc_model_cov.json
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar

sys.path.insert(0, "/home/user/space/rk-4/code")
from inverse_ladder import Model

OUT = "/home/user/space/rk-5/results/"
CC = "/home/user/space/rk-5/data/cc/"
N_SAMP = 3000
rng = np.random.default_rng(7)


def cc_inputs(slib):
    z, H, e = np.genfromtxt(CC + "HzTable_MM_BC03.dat", comments="#", usecols=(0, 1, 2), unpack=True, delimiter=",")
    zm, imf, sl, sps, spsooo = np.genfromtxt(CC + "data_MM20.dat", comments="#", unpack=True)
    fr = [np.interp(z, zm, t) / 100 for t in ([imf, spsooo] + ([sl] if slib else []))]
    return z, H, e, fr


def cov(Hscale, e, fr, diag_frac_of=None):
    """diag_frac_of: None -> absolute errHz; else (H_obs) -> errHz/H_obs * Hscale (fractional diagonal)."""
    d = e if diag_frac_of is None else e / diag_frac_of * Hscale
    C = np.diag(d ** 2)
    for f in fr:
        v = f * Hscale
        C = C + np.outer(v, v)
    return C


def gls_h0(E, H, C):
    Ci = np.linalg.inv(C)
    F = E @ Ci @ E
    return (E @ Ci @ H) / F, 1 / F


def h0_iterated(E, H, e, fr, frac_diag=False, tol=1e-8):
    h0, _ = gls_h0(E, H, cov(H, e, fr, H if frac_diag else None))  # start from the data-scaled solution
    for _ in range(200):
        Hm = h0 * E
        new, var = gls_h0(E, H, cov(Hm, e, fr, H if frac_diag else None))
        if abs(new - h0) < tol:
            return new, var
        h0 = new
    return new, var


def h0_fullML(E, H, e, fr):
    def nll(h0):
        C = cov(h0 * E, e, fr)
        r = H - h0 * E
        return 0.5 * (r @ np.linalg.solve(C, r) + np.linalg.slogdet(C)[1])
    r = minimize_scalar(nll, bounds=(40, 110), method="bounded")
    h = r.x
    d = 1e-3
    curv = (nll(h + d) - 2 * nll(h) + nll(h - d)) / d ** 2
    return h, 1 / curv


def main():
    m = Model(zmin=0.023)
    th, C, chi2, dof = m.fit()
    S = rng.multivariate_normal(th, C, N_SAMP)

    def E_of(s, z):
        return m.H(s, z) / m.H(s, np.array([0.0]))[0]

    rows = []
    for slib in (False, True):
        z, H, e, fr = cc_inputs(slib)
        lab = "IMF+SPS" + (" +stlib" if slib else "")
        Eb = E_of(th, z)
        methods = {
            "data-scaled (age_squeeze.py)": lambda E: gls_h0(E, H, cov(H, e, fr)),
            "model-scaled, iterated": lambda E: h0_iterated(E, H, e, fr),
            "model-scaled, iterated, fractional diagonal": lambda E: h0_iterated(E, H, e, fr, frac_diag=True),
        }
        for mname, fn in methods.items():
            hb, vb = fn(Eb)
            hs, vs = np.array([fn(E_of(s, z)) for s in S]).T
            rows.append(dict(covariance=lab, method=mname, H0_bestfit_nodes=hb, eH0_bestfit_nodes=np.sqrt(vb),
                             H0=hs.mean(), eH0=np.sqrt(vs.mean() + hs.var()), eH0_from_E=hs.std(), n_samples=len(S),
                             chi2_bestfit=float((H - hb * Eb) @ np.linalg.solve(
                                 cov(H if mname.startswith("data") else hb * Eb, e, fr, H if "fractional" in mname else None),
                                 H - hb * Eb))))
        hml, vml = h0_fullML(Eb, H, e, fr)
        rows.append(dict(covariance=lab, method="model-scaled, full Gaussian ML (log-det term; best-fit nodes only)",
                         H0_bestfit_nodes=hml, eH0_bestfit_nodes=np.sqrt(vml), H0=np.nan, eH0=np.nan, eH0_from_E=np.nan,
                         n_samples=0, chi2_bestfit=np.nan))
    df = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 70)
    print(df.round(3).to_string(index=False))
    df.to_csv(OUT + "cc_model_cov.csv", index=False)
    with open(OUT + "cc_model_cov.json", "w") as f:
        json.dump(dict(notes="H0_CC from 15 Moresco BC03 points, E(z) from DESI DR2 BAO + Pantheon+ free-form fit (Laplace samples). "
                             "Baseline = 'model-scaled, iterated'. eH0 = sqrt(<GLS var> + var over E samples).",
                       rows=df.to_dict(orient="records")), f, indent=1, default=float)


if __name__ == "__main__":
    main()
