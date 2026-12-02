"""Independent theta_E from Gaia DR4 epoch astrometry, for a microlensing event with a known photometric trajectory.

For a dark lens the source centroid is displaced by theta_E * u / (u^2 + 2) (u in Einstein units, pointing from the
lens to the source). Gaia measures along-scan (AL) positions per CCD; with scan position angle psi (from north
through east) the AL abscissa is w = dRA* sin(psi) + dDec cos(psi). The model per transit is
    w = x0 sin(psi) + y0 cos(psi) + (pmra sin(psi) + pmdec cos(psi)) (t - tref) + varpi f_AL
        + theta_E (u_E sin(psi) + u_N cos(psi)) / (u^2 + 2),
linear in (x0, y0, pmra, pmdec, varpi, theta_E) once the trajectory u(t) is fixed. The trajectory comes from the
photometric parallax fit (dr4_ml_fit): tau = (t - t0)/tE + pi_E . ds, beta = u0 + pi_E x ds, with the relative
motion parallel to the pi_E vector. Its orientation convention (sign of the motion direction and of the
perpendicular) is not fixed by photometry alone, so all four are tried and the best-fitting one with theta_E > 0
is kept. Drawing trajectories from the photometric MCMC chain gives a self-consistent (theta_E, pi_E) and lens-mass
posterior.

usage: python dr4_ml_astro.py epoch_astrometry_csv photometric_chain.npy source_id [t0par]
"""
import ast
import sys

import numpy as np
import pandas as pd

import dr4_ml_fit as M

NS_PER_DAY = 86400e9


def arr(s):
    return np.array(ast.literal_eval(str(s).replace("nan", "None").replace("NaN", "None").replace("true", "True")
                                     .replace("false", "False")), dtype=object)


def load_transits(path):
    d = pd.read_csv(path)
    rows = []
    for _, r in d.iterrows():
        t = arr(r.obs_time_tcb).astype(float)
        bc = arr(r.obs_time_bary_corr) if isinstance(r.obs_time_bary_corr, str) else np.full(len(t), r.obs_time_bary_corr)
        w = arr(r.centroid_pos_al)
        e = arr(r.centroid_pos_error_al)
        use = arr(r.used_by_agis_al)
        psi = arr(r.scan_pos_angle).astype(float)
        ok = np.array([u is True and w_ is not None and e_ is not None for u, w_, e_ in zip(use, w, e)])
        if ok.sum() < 3:
            continue
        w_, e_ = w[ok].astype(float), e[ok].astype(float)
        wt = 1 / e_ ** 2
        rows.append(dict(t=np.mean((t[ok] + np.array(bc, dtype=float)[ok] if np.ndim(bc) else t[ok]) / NS_PER_DAY),
                         w=(wt * w_).sum() / wt.sum(), e=1 / np.sqrt(wt.sum()), psi=np.radians(np.mean(psi[ok])),
                         fal=float(r.parallax_factor_al), excess=float(r.agis_source_excess_noise)))
    return pd.DataFrame(rows)


def design(tr, theta_dir=None):
    s, c = np.sin(tr.psi.values), np.cos(tr.psi.values)
    dt = (tr.t.values - 2739.375) / 365.25
    cols = [s, c, s * dt, c * dt, tr.fal.values]
    if theta_dir is not None:
        cols.append(theta_dir)
    return np.vstack(cols).T


def wls(X, y, e):
    Xw = X / e[:, None]
    coef, *_ = np.linalg.lstsq(Xw, y / e, rcond=None)
    cov = np.linalg.inv(Xw.T @ Xw)
    chi2 = (((y - X @ coef) / e) ** 2).sum()
    return coef, cov, chi2


def shift_dir(tr, ev_proto, p, conv):
    """AL projection of u/(u^2+2) for trajectory p = (t0, u0, ln tE, piN, piE) and convention conv = (sm, sp)."""
    t0, u0, ltE, pn, pe = p
    ev = ev_proto(tr.t.values)
    tau = (tr.t.values - t0) / np.exp(ltE) + pn * ev.dsn + pe * ev.dse
    beta = u0 + pn * ev.dse - pe * ev.dsn
    piE = np.hypot(pn, pe)
    mhat = np.array([pe, pn]) / piE * conv[0]          # (E, N) unit vector along the relative motion
    nhat = conv[1] * np.array([-mhat[1], mhat[0]])      # perpendicular
    uE = tau * mhat[0] + beta * nhat[0]
    uN = tau * mhat[1] + beta * nhat[1]
    u2 = uE ** 2 + uN ** 2
    return (uE * np.sin(tr.psi.values) + uN * np.cos(tr.psi.values)) / (u2 + 2)


def main(astro_csv, chain_npy, sid, t0par=None, ndraw=400, seed=3):
    tr = load_transits(astro_csv)
    ml = pd.read_csv(M.ML_TABLE).set_index("source_id")
    row = ml.loc[sid]
    t0par = t0par if t0par is not None else row.paczynski2_tmax
    e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
    y = tr.w.values
    proto = lambda t: M.Event(sid, t, np.ones_like(t), np.ones_like(t), t0par, False)
    c0, _, chi0 = wls(design(tr), y, e)
    print(f"{len(tr)} transits; 5-parameter fit chi2 = {chi0:.1f} (dof {len(tr)-5}); "
          f"parallax {c0[4]:.3f} mas, pm ({c0[2]:.2f}, {c0[3]:.2f}) mas/yr")
    ch = np.load(chain_npy)
    rng = np.random.default_rng(seed)
    pbest = np.median(ch, axis=0)
    best = None
    for conv in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        X = design(tr, shift_dir(tr, proto, pbest, conv))
        c, cov, chi = wls(X, y, e)
        print(f"  convention {conv}: theta_E = {c[5]:.3f} +- {np.sqrt(cov[5,5]):.3f} mas, chi2 = {chi:.1f} "
              f"(delta chi2 vs no lensing {chi0 - chi:.1f})")
        if c[5] > 0 and (best is None or chi < best[1]):
            best = (conv, chi)
    if best is None:
        print("no convention gives theta_E > 0")
        return
    conv = best[0]
    th, piE = [], []
    for k in rng.choice(len(ch), ndraw, replace=False):
        p = ch[k]
        X = design(tr, shift_dir(tr, proto, p, conv))
        c, cov, chi = wls(X, y, e)
        s = np.sqrt(cov[5, 5]) * np.sqrt(max(1.0, chi / (len(tr) - 6)))
        th.append(rng.normal(c[5], s))
        piE.append(np.hypot(p[3], p[4]))
    th, piE = np.array(th), np.array(piE)
    Mass = np.where(th > 0, th / (8.144 * piE), 0.0)
    q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(3)
    print(f"adopted convention {conv}: theta_E percentiles {q(th)} mas")
    print(f"pi_E percentiles {q(piE)};  M percentiles {q(Mass)} Msun;  "
          f"P(M>3) = {np.mean(Mass > 3):.2f}, P(M>2) = {np.mean(Mass > 2):.2f}, P(M>1.4) = {np.mean(Mass > 1.4):.3f}")
    print(f"Gaia Level-3 theta_E = {row.paczynski3_einstein_radius:.3f} +- {row.paczynski3_einstein_radius_error:.3f} mas")
    return th, piE, Mass


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]) if len(sys.argv) > 4 else None)
