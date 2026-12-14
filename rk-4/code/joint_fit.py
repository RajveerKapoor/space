"""Joint photometric parallax fit (Gaia G + ground-based light curves), then the transit-level astrometric audit of
theta_E along the joint trajectory, and the lens-mass posterior.

Ground data: ZTF light curves from IRSA (CSV as returned by nph_light_curves); every ZTF object id (field/CCD/filter)
is its own dataset with its own source and blend fluxes and its own error scale.

usage: python joint_fit.py out_prefix source_id [ztf.csv ...]
"""
import json
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import common as C
import event_audit as E
import ulens as U


class DS:
    def __init__(self, name, t, f, fe, geo):
        self.name, self.t, self.f, self.fe0, self.geo = name, t, f, fe, geo
        self.scale = 1.0
        self.keep = np.ones(len(t), bool)

    def A(self, p):
        tau, beta, _, _ = U.trajectory(self.geo, p)
        return U.magnification(np.hypot(tau, beta))

    def lin(self, A):
        k = self.keep
        w = 1 / (self.fe0[k] * self.scale) ** 2
        X = np.vstack([A[k], np.ones(k.sum())]).T
        Xw = X * np.sqrt(w)[:, None]
        c, *_ = np.linalg.lstsq(Xw, self.f[k] * np.sqrt(w), rcond=None)
        return c

    def resid_full(self, p):
        A = self.A(p)
        c = self.lin(A)
        return (self.f - c[0] * A - c[1]) / (self.fe0 * self.scale), c


def load_ztf(path, ra, dec, t0par, min_n=20):
    d = pd.read_csv(path)
    d = d[(d.catflags == 0) & (d.magerr > 0) & (d.magerr < 0.2)]
    out = []
    for (oid, fc), g in d.groupby(["oid", "filtercode"]):
        if len(g) < min_n:
            continue
        t = g.hjd.values - U.JD0
        f = 10 ** (-0.4 * (g.mag.values - 25))
        fe = f * g.magerr.values * np.log(10) / 2.5
        out.append(DS(f"ZTF_{fc}_{oid}", t, f, fe, U.Geometry(t, ra, dec, t0par, scale=1.0)))
    return out


class Joint:
    def __init__(self, sets, sign):
        self.sets, self.sign = sets, sign

    def resid(self, p):
        return np.concatenate([E_[self_keep] for E_, self_keep in
                               ((ds.resid_full(p)[0], ds.keep) for ds in self.sets)])

    def lnprob(self, p):
        t0, u0, tE, pn, pe = p
        if np.sign(u0) != self.sign or not (1 < tE < 5000 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 3):
            return -np.inf
        lp = -np.log(tE)
        for ds in self.sets:
            r, c = ds.resid_full(p)
            fs = c[0] / (c[0] + c[1])
            if c[0] <= 0 or not (0.01 < fs < 1.5):
                return -np.inf
            lp -= 0.5 * (r[ds.keep] ** 2).sum()
        return lp

    def fit(self, t0g, tEg, starts_u0=(0.05, 0.2, 0.5, 1.0)):
        best = None
        s = self.sign
        for u0m in starts_u0:
            for tE0 in (tEg, 2 * tEg, 0.6 * tEg):
                for pn0, pe0 in ((0.05, 0.05), (-0.05, 0.05), (0.05, -0.05), (-0.05, -0.05), (0.3, 0.3), (-0.3, 0.3),
                                 (0.3, -0.3), (-0.3, -0.3), (0.0, 0.01)):
                    x0 = [t0g, s * u0m, tE0, pn0, pe0]
                    lo = [t0g - 300, 0 if s > 0 else -3, 1, -3, -3]
                    hi = [t0g + 300, 3 if s > 0 else 0, 5000, 3, 3]
                    x0 = np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
                    try:
                        r = least_squares(self.resid, x0, bounds=(lo, hi))
                    except Exception:  # noqa: BLE001
                        continue
                    if best is None or r.cost < best.cost:
                        best = r
        return best


def rescale_and_clip(sets, p, nsig=4.0):
    for ds in sets:
        ds.keep[:] = True
        for _ in range(3):
            r, _ = ds.resid_full(p)
            k = ds.keep
            ds.scale *= np.sqrt(max((r[k] ** 2).sum() / max(1, k.sum() - 2), 1e-3))
            r, _ = ds.resid_full(p)
            ds.keep = np.abs(r) < nsig


def sample(J, p0, nwalk=40, nstep=4000, seed=1):
    rng = np.random.default_rng(seed)
    scale = np.abs(np.array([0.5, 0.005, 0.01 * p0[2], 0.005, 0.005]))
    start = []
    tries = 0
    while len(start) < nwalk:
        q = p0 + rng.normal(0, scale)
        tries += 1
        if np.isfinite(J.lnprob(q)):
            start.append(q)
        elif tries % 50 == 0:
            scale *= 0.5
    smp = emcee.EnsembleSampler(nwalk, 5, J.lnprob)
    smp.run_mcmc(np.array(start), nstep, progress=False)
    ch = smp.get_chain(discard=nstep // 2, thin=10, flat=True)
    lp = smp.get_log_prob(discard=nstep // 2, thin=10, flat=True)
    return ch, lp, float(np.mean(smp.acceptance_fraction))


def main(prefix, sid, ztf_files, nstep=4000):
    ml = C.ml_table()
    files = C.epoch_files()
    row = ml.loc[sid]
    a = U.load_astrometry(files[sid])
    ph = U.load_photometry(files[sid])
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = row.t0par if np.isfinite(row.t0par) else row.paczynski2_tmax
    gaia = DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))
    sets = [gaia]
    for z in ztf_files:
        sets += load_ztf(z, ra, dec, t0par)
    print(f"{sid}: datasets " + ", ".join(f"{d.name}({len(d.t)})" for d in sets), flush=True)
    geo_a = U.Geometry(a["t"], ra, dec, t0par)
    summary = dict(source_id=sid, datasets=[d.name for d in sets])
    for sign, tag in ((1, "p"), (-1, "m")):
        for d in sets:
            d.scale, d.keep = 1.0, np.ones(len(d.t), bool)
        J = Joint(sets, sign)
        b = J.fit(row.paczynski2_tmax, max(row.paczynski2_te, 5))
        rescale_and_clip(sets, b.x)
        b = J.fit(b.x[0], b.x[2])
        chi2 = 2 * b.cost
        npts = sum(d.keep.sum() for d in sets)
        fs = {d.name: float((lambda c: c[0] / (c[0] + c[1]))(d.resid_full(b.x)[1])) for d in sets}
        scales = {d.name: round(d.scale, 3) for d in sets}
        # no-parallax comparison (with the same error scales)
        Jn = Joint(sets, sign)
        rn = least_squares(lambda q: Jn.resid([q[0], q[1], q[2], 0.0, 1e-9]), b.x[:3],
                           bounds=([b.x[0] - 300, 0 if sign > 0 else -3, 1], [b.x[0] + 300, 3 if sign > 0 else 0, 5000]))
        ch, lp, acc = sample(J, b.x, nstep=nstep)
        np.save(f"{prefix}_chain_{tag}.npy", ch)
        pbest = ch[np.argmax(lp)]
        chi2_best = -2 * (lp.max() + np.log(pbest[2]))
        fsG = float((lambda c: c[0] / (c[0] + c[1]))(gaia.resid_full(pbest)[1]))
        res, loo, z = E.astrometric_audit(a, geo_a, pbest, min(fsG, 1.0))
        m = E.mass_posterior(a, geo_a, ch, min(fsG, 1.0))
        q = lambda x: [round(float(v), 4) for v in np.percentile(x, [16, 50, 84])]
        out = dict(chi2=chi2_best, npts=int(npts), dchi2_parallax=2 * rn.cost - chi2, acc=acc,
                   t0=q(ch[:, 0]), u0=q(ch[:, 1]), tE=q(ch[:, 2]), piEN=q(ch[:, 3]), piEE=q(ch[:, 4]),
                   piE=q(np.hypot(ch[:, 3], ch[:, 4])), fs=fs, fsG_best=fsG, err_scales=scales,
                   astro={k: round(v, 4) if isinstance(v, float) else v for k, v in res.items()},
                   mass={k: round(v, 4) for k, v in m.items()})
        np.savetxt(f"{prefix}_loo_{tag}.txt", loo, header="scan thetaE err t_mean n", fmt="%.5f")
        np.savetxt(f"{prefix}_rot_{tag}.txt", z, fmt="%.4f")
        summary[tag] = out
        print(f"--- branch u0 {'>' if sign > 0 else '<'} 0 ---")
        print(json.dumps(out, indent=1), flush=True)
    summary["dchi2_m_minus_p"] = summary["m"]["chi2"] - summary["p"]["chi2"]
    print(f"chi2(u0<0) - chi2(u0>0) = {summary['dchi2_m_minus_p']:.2f}")
    with open(f"{prefix}.json", "w") as f:
        json.dump(summary, f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3:])
