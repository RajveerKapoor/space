"""Test every sign convention of the audit from first principles, on real Gaia DR4 scan geometry.

1. Along-scan convention and parallax sign: Gaia's parallax_factor_al must equal the projection of
   -(observer barycentric position) on the AL direction (sin psi, cos psi) in (east, north).
2. Microlensing trajectory and centroid sign: simulate a lens and a source moving on the sky with proper motions and
   parallaxes, compute both images and their light centroid explicitly, fit the photometric (t0, u0, tE, piE)
   parametrisation of ulens.trajectory to the true |u(t)|, and check that ulens.al_template * theta_E reproduces the
   true AL centroid shift (with the physical, positive theta_E).

usage: python validate_conventions.py <epoch_h5>
"""
import sys

import numpy as np
from scipy.optimize import least_squares

import ulens as U


def test_parallax_factor(a):
    obs, _ = U.observer_bary(a["t"])
    e, n = U.unit_vectors(np.radians(a["ra0"]), np.radians(a["dec0"]))
    fe, fn = -(e @ obs), -(n @ obs)
    pred = fe * np.sin(a["psi"]) + fn * np.cos(a["psi"])
    pred_ac = -fe * np.cos(a["psi"]) + fn * np.sin(a["psi"])
    r = np.corrcoef(pred, a["fal"])[0, 1]
    print(f"[1] parallax_factor_al vs -(observer . AL): corr = {r:+.6f}, rms diff = {np.std(pred - a['fal']):.4f} AU, "
          f"max |diff| = {np.max(np.abs(pred - a['fal'])):.4f}")
    rac = np.corrcoef(pred_ac, a["fac"])[0, 1]
    print(f"    parallax_factor_ac vs -(observer . AC), AC = (-cos psi, sin psi): corr = {rac:+.6f}")
    return r > 0.999


def explicit_lensing(t, ra, dec, thetaE, src, lens):
    """True source-image centroid offset (east, north) in mas, and |u|. src/lens = (x0e, x0n, mue, mun, plx) in mas,
    mas/yr; positions relative to the reference point at t=t_ref."""
    obs, _ = U.observer_bary(t)
    e, n = U.unit_vectors(ra, dec)
    pe, pn = -(e @ obs), -(n @ obs)  # parallax factors (AU)
    yr = (t - 3000.0) / 365.25

    def pos(o):
        return o[0] + o[2] * yr + o[4] * pe, o[1] + o[3] * yr + o[4] * pn

    se, sn = pos(src)
    le, ln = pos(lens)
    ue, un = (se - le) / thetaE, (sn - ln) / thetaE  # source relative to lens
    u = np.hypot(ue, un)
    th_p = (u + np.sqrt(u ** 2 + 4)) / 2
    th_m = (u - np.sqrt(u ** 2 + 4)) / 2
    a_p = (u ** 2 + 2) / (2 * u * np.sqrt(u ** 2 + 4)) + 0.5
    a_m = (u ** 2 + 2) / (2 * u * np.sqrt(u ** 2 + 4)) - 0.5
    cen = (a_p * th_p + a_m * th_m) / (a_p + a_m)  # along the lens->source axis, from the lens, in theta_E units
    ce = le + cen * thetaE * ue / u
    cn = ln + cen * thetaE * un / u
    return ce - se, cn - sn, u, (se, sn, le, ln)


def test_lensing(a, seed=1):
    rng = np.random.default_rng(seed)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t = np.linspace(a["t"].min(), a["t"].max(), 800)
    ok_all = True
    for trial in range(6):
        thetaE = rng.uniform(1, 4)
        plx_s, plx_l = 0.12, rng.uniform(0.2, 1.0)
        mus = rng.normal(0, 3, 2)
        mul = rng.normal(0, 6, 2)
        t_close = rng.uniform(t.min() + 300, t.max() - 300)
        # place the lens so that it passes the source near t_close with impact ~0.3 theta_E
        yr_c = (t_close - 3000.0) / 365.25
        rel = mul - mus
        perp = np.array([-rel[1], rel[0]]) / np.hypot(*rel)
        off = rng.uniform(-0.5, 0.5) * thetaE * perp
        src = (0.0, 0.0, mus[0], mus[1], plx_s)
        lens = (-(rel[0]) * yr_c + off[0], -(rel[1]) * yr_c + off[1], mul[0], mul[1], plx_l)
        de, dn, u_true, _ = explicit_lensing(t, ra, dec, thetaE, src, lens)
        # expected microlensing parameters: piE along mu_rel(lens - source), |piE| = pi_rel/thetaE
        pirel = plx_l - plx_s
        piE_true = pirel / thetaE * rel / np.hypot(*rel)  # (east, north), heliocentric direction
        # fit the photometric parametrisation to the true |u(t)|
        t0par = t_close
        geo = U.Geometry(t, ra, dec, t0par)
        tE0 = thetaE / np.hypot(*rel) * 365.25

        def resid(p):
            tau, beta, ue, un = U.trajectory(geo, p)
            return np.hypot(tau, beta) - u_true

        best = None
        for s in (1, -1):
            for pe0, pn0 in ((piE_true[0], piE_true[1]), (-piE_true[0], -piE_true[1])):
                x0 = [t_close, s * 0.2, tE0, pn0, pe0]
                r = least_squares(resid, x0)
                if best is None or r.cost < best.cost:
                    best = r
        p = best.x
        psi = rng.uniform(0, 2 * np.pi, len(t))
        true_al = de * np.sin(psi) + dn * np.cos(psi)
        model_al = thetaE * U.al_template(geo, p, psi)
        err = np.max(np.abs(true_al - model_al))
        ok = err < 0.02 * thetaE and best.cost < 1e-4
        ok_all &= ok
        print(f"[2] trial {trial}: thetaE={thetaE:.2f} piE_true(E,N)=({piE_true[0]:+.3f},{piE_true[1]:+.3f}) "
              f"fit(E,N)=({p[4]:+.3f},{p[3]:+.3f}) u0={p[1]:+.3f} |u| rms={np.sqrt(2*best.cost/len(t)):.1e}; "
              f"max|AL true - model| = {err:.4f} mas (peak shift {np.max(np.abs(true_al)):.3f}) {'OK' if ok else 'FAIL'}")
    return ok_all


if __name__ == "__main__":
    a = U.load_astrometry(sys.argv[1])
    print(f"{len(a['t'])} transits, ra0={a['ra0']:.5f} dec0={a['dec0']:.5f}")
    r1 = test_parallax_factor(a)
    r2 = test_lensing(a)
    print("ALL CONVENTIONS VERIFIED" if (r1 and r2) else "CONVENTION TEST FAILED")
