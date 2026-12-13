"""Joint photometric + astrometric microlensing fit to Gaia DR4 epoch data, with free blending, both signs of u0,
and the lens's kinematics. Written for Izanamisia (Gaia DR4 4511290951726598656); runs on any lens in gaia-dr4-epoch/.

Model. G flux F(t) = F0 [fs A(t) + 1 - fs]; A(t) from a point-source point-lens with annual parallax (geocentric
formalism, dr4_ml_fit.Event). The AL centroid of the total light, relative to its baseline position, is
    dx(t) = g(t) theta_E u(t)/(u^2+2) + Delta [g(t) - fs],    g = fs A / (fs A + 1 - fs),
projected on the scan direction, where Delta is the offset of the source from any unlensed blend (any brightness,
any position, the lens itself included). Nonlinear parameters t0, u0, ln tE, piE_N, piE_E, fs in (0.02, 1];
linear and profiled: F0, the five astrometric parameters, theta_E, Delta_E, Delta_N. Orientation convention (-1,-1)
from dr4_ml_lens_scan.calibrate. The u0 > 0 and u0 < 0 solutions are sampled separately and combined with
Laplace-approximation evidences.

Kinematics. mu_rel,geo = theta_E/tE along piE; heliocentric with Earth's velocity at t0; lens proper motion =
source proper motion (Gaia Level 3) + mu_rel,hel; D_L = 1/(pi_rel + pi_S). The tangential peculiar velocity is
measured against a star on a circular orbit (v_c = 236 km/s, astropy Galactocentric defaults) at the lens position.

usage: python dr4_ml_astrojoint.py h5 out_dir [nstep]
"""
import os
import sys

import astropy.units as u
import emcee
import numpy as np
import pandas as pd
from astropy.coordinates import ICRS, Galactocentric, SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
from scipy.optimize import minimize

import dr4_ml_astro as A
import dr4_ml_fit as M
import dr4_ml_lens_scan as S

CONV = (-1, -1)


class Joint:
    def __init__(self, h5):
        self.sid, self.tr, ph = S.load_h5(h5)
        self.row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[self.sid]
        d = ph[ph.g_flux.notna() & ph.g_flux_error.notna() & (ph.g_flux > 0) & (ph.g_flux_error > 0)]
        self.t, self.f, self.fe = d.g_obs_time.values, d.g_flux.values, d.g_flux_error.values
        t0p = self.row.paczynski2_tmax
        self.EP = M.Event(self.sid, self.t, self.f, self.fe, t0p, False)
        tr = self.tr
        self.EA = M.Event(self.sid, tr.t.values, np.ones(len(tr)), np.ones(len(tr)), t0p, False)
        self.e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
        self.s, self.c = np.sin(tr.psi.values), np.cos(tr.psi.values)
        self.X5 = A.design(tr)
        self.sign = 0

    @staticmethod
    def _geom(p, E, tt):
        t0, u0, ltE, pn, pe = p
        return (tt - t0) / np.exp(ltE) + pn * E.dsn + pe * E.dse, u0 + pn * E.dse - pe * E.dsn

    def parts(self, q):
        p, fs = q[:5], q[5]
        tau, beta = self._geom(p, self.EP, self.t)
        u2 = tau ** 2 + beta ** 2
        g = fs * (u2 + 2) / np.sqrt(u2 * (u2 + 4)) + 1 - fs
        F0 = (self.EP.w * self.f * g).sum() / (self.EP.w * g * g).sum()
        chip = (((self.f - F0 * g) / self.fe) ** 2).sum()
        tau, beta = self._geom(p, self.EA, self.tr.t.values)
        u2 = tau ** 2 + beta ** 2
        Aa = (u2 + 2) / np.sqrt(u2 * (u2 + 4))
        ga = fs * Aa / (fs * Aa + 1 - fs)
        pn, pe = p[3], p[4]
        mh = np.array([pe, pn]) / np.hypot(pn, pe) * CONV[0]
        nh = CONV[1] * np.array([-mh[1], mh[0]])
        uE, uN = tau * mh[0] + beta * nh[0], tau * mh[1] + beta * nh[1]
        cols = [self.X5, (ga * (uE * self.s + uN * self.c) / (u2 + 2))[:, None]]
        if fs < 0.999:
            cols += [((ga - fs) * self.s)[:, None], ((ga - fs) * self.c)[:, None]]
        X = np.hstack(cols)
        Xw = X / self.e[:, None]
        coef, *_ = np.linalg.lstsq(Xw, self.tr.w.values / self.e, rcond=None)
        chia = (((self.tr.w.values - X @ coef) / self.e) ** 2).sum()
        cov = np.linalg.inv(Xw.T @ Xw)
        return chip, chia, coef[5], np.sqrt(cov[5, 5])

    def lnp(self, q):
        t0, u0, ltE, pn, pe, fs = q
        if self.sign * u0 < 0 or not (0.02 < fs <= 1 and -1 < ltE < 9 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 5):
            return -np.inf
        chip, chia, _, _ = self.parts(q)
        return -0.5 * (chip + chia)

    def run(self, sign, start, nstep=8000, nwalk=40, seed=1):
        self.sign = sign
        rng = np.random.default_rng(seed)
        best = None
        for _ in range(60):
            q = np.r_[start[rng.integers(len(start))], rng.uniform(0.5, 1.0)]
            q[1] = sign * abs(q[1]) * rng.uniform(0.5, 1.5)
            q[3:5] += rng.normal(0, 0.15, 2)
            q[2] += rng.normal(0, 0.3)
            if not np.isfinite(self.lnp(q)):
                continue
            r = minimize(lambda x: -self.lnp(x) if np.isfinite(self.lnp(x)) else 1e12, q, method="Nelder-Mead",
                         options=dict(maxiter=4000, xatol=1e-5, fatol=1e-4))
            if best is None or r.fun < best.fun:
                best = r
        p0 = []
        while len(p0) < nwalk:
            q = best.x + rng.normal(0, [0.5, 0.005, 0.01, 0.005, 0.005, 0.01])
            if np.isfinite(self.lnp(q)):
                p0.append(q)
        smp = emcee.EnsembleSampler(nwalk, 6, self.lnp)
        smp.run_mcmc(np.array(p0), nstep, progress=False)
        ch = smp.get_chain(discard=nstep // 3, thin=10, flat=True)
        lmax = smp.get_log_prob(flat=True).max()
        lnZ = lmax + 0.5 * np.linalg.slogdet(2 * np.pi * np.cov(ch.T))[1]
        Q = ch[rng.choice(len(ch), 1500, replace=False)]
        th = []
        for q in Q:
            _, chia, a, sa = self.parts(q)
            th.append(rng.normal(a, sa * np.sqrt(max(1, chia / (len(self.tr) - 9)))))
        return dict(chain=ch, Q=Q, th=np.array(th), lmax=lmax, lnZ=lnZ,
                    acc=smp.acceptance_fraction.mean(), tau=smp.get_autocorr_time(discard=nstep // 3, quiet=True))

    def kinematics(self, Q, th, seed=5):
        rng = np.random.default_rng(seed)
        row, sid = self.row, self.sid
        ok = th > 0
        Q, th = Q[ok], th[ok]
        piE = np.hypot(Q[:, 3], Q[:, 4])
        ang = np.arctan2(Q[:, 4], Q[:, 3])
        mu = th / np.exp(Q[:, 2]) * 365.25
        ra, dec = M.radec(sid)
        _, v = get_body_barycentric_posvel("earth", Time(row.paczynski2_tmax + M.JD0, format="jd", scale="tcb"))
        v = v.xyz.to_value("au/yr")
        vN = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]) @ v
        vE = np.array([-np.sin(ra), np.cos(ra), 0]) @ v
        pirel = th * piE
        mN, mE = mu * np.cos(ang) + vN * pirel, mu * np.sin(ang) + vE * pirel
        n = len(th)
        pis = np.clip(rng.normal(row.paczynski3_varpi_source, row.paczynski3_varpi_source_error, n), 0.02, None)
        pmra = row.paczynski3_pmra_source + mE + rng.normal(0, row.paczynski3_pmra_source_error, n)
        pmdec = row.paczynski3_pmdec_source + mN + rng.normal(0, row.paczynski3_pmdec_source_error, n)
        DL = 1 / (pirel + pis)
        s = SkyCoord(ra=np.full(n, np.degrees(ra)) * u.deg, dec=np.full(n, np.degrees(dec)) * u.deg, distance=DL * u.kpc)
        g = s.transform_to(Galactocentric())
        x, y, z = g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)
        R = np.hypot(x, y)
        g2 = Galactocentric(x=x * u.kpc, y=y * u.kpc, z=z * u.kpc, v_x=236 * y / R * u.km / u.s,
                            v_y=-236 * x / R * u.km / u.s, v_z=np.zeros(n) * u.km / u.s)
        i = SkyCoord(g2).transform_to(ICRS())
        er, ed = i.pm_ra_cosdec.to_value(u.mas / u.yr), i.pm_dec.to_value(u.mas / u.yr)
        vt = 4.74047 * np.hypot(pmra - er, pmdec - ed) * DL
        return dict(mu_hel=np.hypot(mN, mE), DL=DL, pmra=pmra, pmdec=pmdec, vpec=vt)


def main(h5, out_dir, nstep=8000):
    os.makedirs(out_dir, exist_ok=True)
    J = Joint(h5)
    name = S.NAMES.get(J.sid, str(J.sid))
    logf = open(os.path.join(out_dir, f"joint_{name}.log"), "w")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")

    pc = lambda x: "/".join(f"{v:.3g}" for v in np.percentile(x, [2.3, 16, 50, 84, 97.7]))
    start = np.load(os.path.join(os.path.dirname(h5), "..", "rk-3", "results", "blackhole", "dr4", "microlensing",
                                 "lens_scan", f"chain_{J.sid}_noblend.npy"))
    log(f"{name} (Gaia DR4 {J.sid}): joint G photometry + AL astrometry, free blending at any offset; "
        "percentiles 2.3/16/50/84/97.7")
    res = {}
    for sign, lab in ((-1, "u0<0"), (1, "u0>0")):
        r = J.run(sign, start, nstep)
        res[lab] = r
        ch, th, Q = r["chain"], r["th"], r["Q"]
        piE = np.hypot(Q[:, 3], Q[:, 4])
        Ms = np.where(th > 0, th / (M.KAPPA * piE), 0)
        r["M"] = Ms
        k = J.kinematics(Q, th)
        r["kin"] = k
        log(f"[{lab}] max lnL {r['lmax']:.2f} (chi2 {-2 * r['lmax']:.1f}), lnZ {r['lnZ']:.2f}, acceptance "
            f"{r['acc']:.2f}, autocorrelation {np.max(r['tau']):.0f} steps of {nstep}")
        log(f"  fs {pc(ch[:, 5])}; u0 {pc(ch[:, 1])}; tE {pc(np.exp(ch[:, 2]))} d; piE {pc(piE)}")
        log(f"  theta_E {pc(th)} mas; M {pc(Ms)} Msun; P(M>3) {np.mean(Ms > 3):.3f}")
        log(f"  mu_rel,hel {pc(k['mu_hel'])} mas/yr; D_L {pc(k['DL'])} kpc; lens pm ({np.median(k['pmra']):.1f}, "
            f"{np.median(k['pmdec']):.1f}) mas/yr; tangential peculiar velocity {pc(k['vpec'])} km/s; "
            f"P(>50) {np.mean(k['vpec'] > 50):.3f}, P(>100) {np.mean(k['vpec'] > 100):.3f}")
    w = np.exp(res["u0<0"]["lnZ"] - res["u0>0"]["lnZ"])
    fn = w / (1 + w)
    rng = np.random.default_rng(0)
    pick = rng.random(20000) < fn
    mix = lambda a, b: np.where(pick, rng.choice(a, 20000), rng.choice(b, 20000))
    Mm = mix(res["u0<0"]["M"], res["u0>0"]["M"])
    vm = mix(res["u0<0"]["kin"]["vpec"], res["u0>0"]["kin"]["vpec"])
    Dm = mix(res["u0<0"]["kin"]["DL"], res["u0>0"]["kin"]["DL"])
    log(f"Combined: Z(u0<0)/Z(u0>0) = {w:.2f} -> weight {fn:.2f} on u0<0")
    log(f"  M {pc(Mm)} Msun; P(M>3) {np.mean(Mm > 3):.3f}; P(M>2.5) {np.mean(Mm > 2.5):.3f}")
    log(f"  D_L {pc(Dm)} kpc; tangential peculiar velocity {pc(vm)} km/s; P(>50) {np.mean(vm > 50):.3f}")
    for lab in res:
        np.save(os.path.join(out_dir, f"joint_{J.sid}_{lab.replace('<', 'neg').replace('>', 'pos')}.npy"), res[lab]["chain"])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8000)
