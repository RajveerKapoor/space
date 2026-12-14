"""Transit-by-transit audit of the Gaia DR4 astrometric Einstein radius of one microlensing event.

Steps (all with the sign-verified model of ulens.py, so a physical theta_E is positive):
 1. Photometric parallax fit to the Gaia G epoch photometry, free blending (source fraction fs), errors rescaled to
    chi2/dof = 1, separately for u0 > 0 and u0 < 0 (the ecliptic degeneracy); optional emcee posterior per branch.
 2. Astrometric fit of the per-transit AL positions: 5 source parameters + theta_E, with the lensing template diluted
    by blend light, errors = formal (+) AGIS excess noise, rescaled if chi2/dof > 1.
 3. Robustness: (a) Student-t (nu = 4) fit; (b) leave-one-scan-out; (c) dropping scans whose photometry deviates
    > 3 sigma from the photometric model (the OGLE-2015-BLG-0142 failure mode); (d) a blend-shift nuisance term
    (photocentre motion towards the source as it brightens); (e) rotation null test: theta_E for the trajectory
    rotated by phi on the sky; a real deflection peaks at phi = 0 and its significance there should exceed what the
    other orientations produce.

usage: python event_audit.py [--mcmc] out_prefix source_id [source_id ...]
"""
import json
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import common as C
import ulens as U


# ------------------------------------------------------------------ photometry
class Phot:
    def __init__(self, ph, ra, dec, t0par):
        self.t, self.f, self.fe0 = ph["t"], ph["f"], ph["fe"]
        self.tid = ph["transit_id"]
        self.geo = U.Geometry(self.t, ra, dec, t0par)
        self.scale = 1.0
        self.keep = np.ones(len(self.t), bool)

    @property
    def fe(self):
        return self.fe0 * self.scale

    def model(self, p, keep=None):
        tau, beta, _, _ = U.trajectory(self.geo, p)
        A = U.magnification(np.hypot(tau, beta))
        k = self.keep if keep is None else keep
        w = 1 / self.fe[k] ** 2
        X = np.vstack([A[k], np.ones(k.sum())]).T
        Xw = X * np.sqrt(w)[:, None]
        coef, *_ = np.linalg.lstsq(Xw, self.f[k] * np.sqrt(w), rcond=None)
        return A, coef  # flux = coef[0] * A + coef[1]

    def resid(self, p):
        A, c = self.model(p)
        return ((self.f - c[0] * A - c[1]) / self.fe)[self.keep]

    def lnprob(self, p):
        t0, u0, tE, pn, pe = p
        if not (1 < tE < 5000 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 3):
            return -np.inf
        A, c = self.model(p)
        fs = c[0] / (c[0] + c[1])
        if c[0] <= 0 or not (0.02 < fs < 1.5):
            return -np.inf
        r = ((self.f - c[0] * A - c[1]) / self.fe)[self.keep]
        return -0.5 * (r ** 2).sum() - np.log(tE)  # flat in ln tE

    def fit_branch(self, row, sign):
        t0g = row.paczynski2_tmax
        tEg = max(row.paczynski2_te, 5)
        best = None
        for u0m in (abs(row.paczynski2_u0), 0.05, 0.2, 0.5, 1.0):
            for pn0, pe0 in ((row.paczynski2_parallax_north, row.paczynski2_parallax_east), (0.05, 0.05),
                             (-0.05, 0.05), (0.05, -0.05), (-0.05, -0.05), (0.3, 0.3), (-0.3, 0.3), (0.3, -0.3),
                             (-0.3, -0.3)):
                x0 = [t0g, sign * max(u0m, 1e-3), tEg, pn0, pe0]
                lo = [t0g - 300, 0 if sign > 0 else -3, 1, -3, -3]
                hi = [t0g + 300, 3 if sign > 0 else 0, 5000, 3, 3]
                x0 = np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
                try:
                    r = least_squares(self.resid, x0, bounds=(lo, hi))
                except Exception:  # noqa: BLE001
                    continue
                if best is None or r.cost < best.cost:
                    best = r
        return best


def photometric_solution(ph, row, ra, dec, t0par):
    P = Phot(ph, ra, dec, t0par)
    out = {}
    # first pass: rescale errors and flag photometric outliers from the better branch
    for it in range(2):
        sols = {s: P.fit_branch(row, s) for s in (1, -1)}
        sbest = min(sols, key=lambda s: sols[s].cost)
        r = P.resid(sols[sbest].x)
        dof = max(1, P.keep.sum() - 7)
        P.scale *= np.sqrt(max((r ** 2).sum() / dof, 1e-3))
        A, c = P.model(sols[sbest].x)
        full = (P.f - c[0] * A - c[1]) / P.fe
        P.keep = np.abs(full) < 4
    sols = {s: P.fit_branch(row, s) for s in (1, -1)}
    A_all = {}
    for s, r in sols.items():
        A, c = P.model(r.x)
        full = (P.f - c[0] * A - c[1]) / P.fe
        out[s] = dict(p=r.x, chi2=2 * r.cost, fs=c[0] / (c[0] + c[1]), resid=full)
    return P, out


# ------------------------------------------------------------------ astrometry
def design(a, cols_extra=()):
    s, c = np.sin(a["psi"]), np.cos(a["psi"])
    dt = (a["t"] - 2739.375) / 365.25
    return np.vstack([s, c, s * dt, c * dt, a["fal"], *cols_extra]).T


def wls(X, y, e, k=None):
    k = np.ones(len(y), bool) if k is None else k
    Xw = X[k] / e[k, None]
    coef, *_ = np.linalg.lstsq(Xw, y[k] / e[k], rcond=None)
    cov = np.linalg.inv(Xw.T @ Xw)
    chi2 = float((((y[k] - X[k] @ coef) / e[k]) ** 2).sum())
    return coef, cov, chi2


def student_t(X, y, e, nu=4.0, it=30):
    w = np.ones(len(y))
    for _ in range(it):
        ee = e / np.sqrt(w)
        coef, cov, _ = wls(X, y, ee)
        r = (y - X @ coef) / e
        w = (nu + 1) / (nu + r ** 2)
    return coef, cov


def lens_template(a, geo, p, fs, phi=0.0):
    """Diluted AL template for the trajectory p, optionally rotated by phi (rad) on the sky."""
    tau, beta, ue, un = U.trajectory(geo, p)
    if phi:
        c, s = np.cos(phi), np.sin(phi)
        ue, un = c * ue - s * un, s * ue + c * un
    u2 = ue ** 2 + un ** 2
    A = U.magnification(np.sqrt(u2))
    dil = fs * A / (fs * A + 1 - fs) if fs < 1 else np.ones_like(A)
    return -(ue * np.sin(a["psi"]) + un * np.cos(a["psi"])) / (u2 + 2) * dil, A


def blend_shift_cols(a, A, fs):
    fsx = np.clip(fs, 0.1, 0.95)
    h = (A - 1) / (fsx * A + 1 - fsx)
    return [h * np.sin(a["psi"]), h * np.cos(a["psi"])]


ERR_K = 1.0  # empirical error-scale calibration (calib_errors.py), applied on top of the chi2 rescaling


def calib_k(g, path=None):
    """k(G) from results/error_calibration.json."""
    import json
    import os
    path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "error_calibration.json")
    for b in json.load(open(path))["bins"]:
        if b["g_lo"] < g <= b["g_hi"]:
            return b["k"]
    return 1.0


def astrometric_audit(a, geo, p, fs, phot_bad_tid=()):
    y = a["w"]
    e0 = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    tm, A = lens_template(a, geo, p, fs)
    X0 = design(a)
    X = design(a, [tm])
    _, _, chi0 = wls(X0, y, e0)
    coef, cov, chi = wls(X, y, e0)
    dof = len(y) - 6
    s = np.sqrt(max(1.0, chi / dof)) * ERR_K
    res = dict(n=len(y), chi2_5p=chi0, chi2=chi, dof=dof, err_scale=s, err_k=ERR_K, dchi2=chi0 - chi,
               thetaE=coef[5], thetaE_err=np.sqrt(cov[5, 5]) * s)
    e = e0 * s
    # (a) Student-t
    ct, cvt = student_t(X, y, e0)
    res.update(thetaE_t=ct[5], thetaE_t_err=np.sqrt(cvt[5, 5]) * s)
    # (b) leave-one-scan-out
    g = U.scan_groups(a["t"])
    loo = []
    for k in np.unique(g):
        m = g != k
        c, cv, _ = wls(X, y, e, m)
        loo.append((k, c[5], np.sqrt(cv[5, 5]), a["t"][g == k].mean(), (g == k).sum()))
    loo = np.array(loo)
    kmin = np.argmin(loo[:, 1])
    res.update(loo_min=loo[kmin, 1], loo_min_err=loo[kmin, 2], loo_min_t=loo[kmin, 3], loo_max=loo[:, 1].max(),
               loo_nscans=len(loo), loo_max_shift_sigma=(res["thetaE"] - loo[kmin, 1]) / res["thetaE_err"])
    # (c) drop scans containing photometric outliers
    bad = np.isin(a["transit_id"], np.array(list(phot_bad_tid), dtype=np.int64)) if len(phot_bad_tid) else \
        np.zeros(len(y), bool)
    badscan = np.isin(g, np.unique(g[bad]))
    if badscan.any():
        c, cv, _ = wls(X, y, e, ~badscan)
        res.update(thetaE_nophotout=c[5], thetaE_nophotout_err=np.sqrt(cv[5, 5]), n_photout_transits=int(badscan.sum()))
    else:
        res.update(thetaE_nophotout=res["thetaE"], thetaE_nophotout_err=res["thetaE_err"], n_photout_transits=0)
    # (d) blend-shift nuisance
    Xb = design(a, [tm, *blend_shift_cols(a, A, fs)])
    cb, cvb, chib = wls(Xb, y, e)
    res.update(thetaE_blendshift=cb[5], thetaE_blendshift_err=np.sqrt(cvb[5, 5]),
               blendshift_mas=float(np.hypot(cb[6], cb[7])), dchi2_blendshift=(chi - chib * s ** 2) / s ** 2)
    # (e) rotation null test
    phis = np.radians(np.arange(0, 360, 10))
    z = []
    for ph in phis:
        tmr, _ = lens_template(a, geo, p, fs, ph)
        c, cv, _ = wls(design(a, [tmr]), y, e)
        z.append(c[5] / np.sqrt(cv[5, 5]))
    z = np.array(z)
    # expected z(phi) for a pure signal at phi = 0: z0 * C(phi), C = correlation of the templates after the
    # 5-parameter astrometric model is projected out
    W = 1 / e ** 2
    Q, _ = np.linalg.qr(X0 * np.sqrt(W)[:, None])
    def proj(v):
        vw = v * np.sqrt(W)
        return vw - Q @ (Q.T @ vw)
    T0 = proj(tm)
    Cphi = []
    for ph in phis:
        Tp = proj(lens_template(a, geo, p, fs, ph)[0])
        Cphi.append(float(T0 @ Tp / np.sqrt((T0 @ T0) * (Tp @ Tp))))
    Cphi = np.array(Cphi)
    far = slice(4, 33)
    exp_rms = float(np.sqrt(np.mean((z[0] * Cphi[far]) ** 2) + 1.0))
    resid_rms = float(np.sqrt(np.mean((z[far] - z[0] * Cphi[far]) ** 2)))
    res.update(z_rot_expected_rms=exp_rms, z_rot_resid_rms=resid_rms)
    res.update(z_phys=z[0], z_rot_best=float(z.max()), phi_rot_best=float(np.degrees(phis[np.argmax(z)])),
               z_rot_rms=float(np.sqrt(np.mean(np.r_[z[4:33]] ** 2))),  # orientations >= 40 deg from physical
               frac_rot_exceed=float(np.mean(z[4:33] >= z[0])))
    return res, loo, z


def run_event(sid, ml, files, mcmc=False, nwalk=32, nstep=2500):
    row = ml.loc[sid]
    a = U.load_astrometry(files[sid])
    ph = U.load_photometry(files[sid])
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = row.t0par if np.isfinite(row.t0par) else row.paczynski2_tmax
    P, sols = photometric_solution(ph, row, ra, dec, t0par)
    geo_a = U.Geometry(a["t"], ra, dec, t0par)
    out = dict(source_id=sid, g=a["g_mag"], n_astro=len(a["t"]), n_phot=len(ph["t"]), excess=a["excess"],
               gaia_thetaE=row.paczynski3_einstein_radius, gaia_thetaE_err=row.paczynski3_einstein_radius_error,
               gaia_piE=float(np.hypot(row.paczynski2_parallax_north, row.paczynski2_parallax_east)),
               gaia_tE=row.paczynski2_te, phot_err_scale=P.scale)
    branches = {}
    for s in (1, -1):
        sol = sols[s]
        bad_tid = P.tid[np.abs(sol["resid"]) > 3]
        res, loo, z = astrometric_audit(a, geo_a, sol["p"], min(sol["fs"], 1.0), bad_tid)
        t0, u0, tE, pn, pe = sol["p"]
        tag = "p" if s > 0 else "m"
        b = dict(t0=t0, u0=u0, tE=tE, piEN=pn, piEE=pe, piE=float(np.hypot(pn, pe)), fs=sol["fs"],
                 chi2_phot=sol["chi2"], n_phot_out3=int(len(bad_tid)), **res)
        branches[tag] = (b, loo, z)
        out.update({f"{k}_{tag}": v for k, v in b.items()})
    out["dchi2_phot_m_minus_p"] = out["chi2_phot_m"] - out["chi2_phot_p"]
    if mcmc:
        for s in (1, -1):
            tag = "p" if s > 0 else "m"
            ch = sample_branch(P, sols[s]["p"], nwalk, nstep)
            np.save(f"{OUT}_chain_{sid}_{tag}.npy", ch)
            m = mass_posterior(a, geo_a, ch, sols[s]["fs"])
            out.update({f"{k}_{tag}": v for k, v in m.items()})
    return out, branches


def sample_branch(P, p0, nwalk, nstep, seed=1):
    rng = np.random.default_rng(seed)
    scale = np.abs(np.array([1.0, 0.01, 0.02 * p0[2], 0.01, 0.01]))
    start = []
    while len(start) < nwalk:
        q = p0 + rng.normal(0, scale)
        if np.sign(q[1]) == np.sign(p0[1]) and np.isfinite(P.lnprob(q)):
            start.append(q)
        else:
            scale *= 0.8

    def lp(q):
        return P.lnprob(q) if np.sign(q[1]) == np.sign(p0[1]) else -np.inf

    smp = emcee.EnsembleSampler(nwalk, 5, lp)
    smp.run_mcmc(np.array(start), nstep, progress=False)
    return smp.get_chain(discard=nstep // 2, thin=10, flat=True)


def mass_posterior(a, geo, ch, fs, ndraw=600, seed=2):
    rng = np.random.default_rng(seed)
    y = a["w"]
    e0 = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    th, pi = [], []
    for k in rng.choice(len(ch), min(ndraw, len(ch)), replace=False):
        p = ch[k]
        tm, _ = lens_template(a, geo, p, min(fs, 1.0))
        c, cv, chi = wls(design(a, [tm]), y, e0)
        s = np.sqrt(max(1.0, chi / (len(y) - 6)))
        th.append(rng.normal(c[5], np.sqrt(cv[5, 5]) * s))
        pi.append(np.hypot(p[3], p[4]))
    th, pi = np.array(th), np.array(pi)
    # physical prior theta_E > 0 (flat): keep draws with theta_E > 0
    pos = th > 0
    M = th[pos] / (U.KAPPA * pi[pos])
    q = lambda x, v: float(np.percentile(x, v)) if len(x) else np.nan
    return dict(post_thetaE_16=q(th, 16), post_thetaE_50=q(th, 50), post_thetaE_84=q(th, 84),
                post_P_thetaE_pos=float(pos.mean()), post_piE_16=q(pi, 16), post_piE_50=q(pi, 50),
                post_piE_84=q(pi, 84), M_2p3=q(M, 2.3), M_16=q(M, 16), M_50=q(M, 50), M_84=q(M, 84),
                M_97p7=q(M, 97.7), P_M_gt3=float(np.mean(M > 3)) if len(M) else np.nan,
                P_M_gt5=float(np.mean(M > 5)) if len(M) else np.nan)


OUT = "audit"

if __name__ == "__main__":
    args = sys.argv[1:]
    mc = False
    if args[0] == "--mcmc":
        mc, args = True, args[1:]
    OUT = args[0]
    ids = [int(x) for x in args[1:]]
    ml = C.ml_table()
    files = C.epoch_files()
    rows = []
    for sid in ids:
        if sid not in files:
            print(sid, "no epoch file")
            continue
        o, br = run_event(sid, ml, files, mc)
        rows.append(o)
        for tag in ("p", "m"):
            b, loo, z = br[tag]
            np.savetxt(f"{OUT}_loo_{sid}_{tag}.txt", loo, header="scan thetaE err t_mean n_transits", fmt="%.5f")
        short = {k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items()}
        print(json.dumps(short), flush=True)
    pd.DataFrame(rows).to_csv(f"{OUT}.csv", index=False)
