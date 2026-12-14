"""Full audit of one Gaia DR4 lens-mass candidate: photometric trajectory (Gaia G, optionally + ZTF), the
transit-level astrometric battery, the direction test, and a joint (photometry x astrometry) mass posterior.

Direction test: a lens deflects the source along its own trajectory, whose direction on the sky is that of pi_E.
So the astrometric signal must peak at rotation phi = 0 of the photometric trajectory. The script compares
 - z(phi): theta_E / sigma for the MAP trajectory rotated by phi (a real deflection peaks near 0 and is negative
   near 180 deg), with
 - the photometric posterior of the trajectory direction (spread of atan2(piE_E, piE_N) about the MAP).
Joint posterior: each photometric posterior draw is weighted by the astrometric likelihood marginalised over
theta_E >= 0 (flat prior); theta_E is drawn from the corresponding truncated normal; M = theta_E / (kappa pi_E).
The mean photometric chi2 of the weighted draws minus that of the unweighted draws ("phot penalty") measures how far
the astrometry has to pull the photometric solution.

usage: python candidate_audit.py out_dir source_id [ztf.csv ...]
"""
import json
import os
import sys

import emcee
import numpy as np
from scipy import stats
from scipy.optimize import least_squares

import common as C
import event_audit as E
import joint_fit as J
import ulens as U

FS_MIN, FS_MAX = float(os.environ.get("FS_MIN", "0.02")), 1.3  # FS_MIN=0.5 selects the unblended mode


class Model(J.Joint):
    """Joint photometric model with physical source fractions enforced in the least-squares fit too."""

    def resid(self, p):
        out = []
        for ds in self.sets:
            r, c = ds.resid_full(p)
            fs = c[0] / (c[0] + c[1]) if (c[0] + c[1]) != 0 else 99
            pen = 0.0
            # the source-fraction range is imposed on Gaia (whose blend sets the dilution and the dark-lens test);
            # ground light curves only need a positive source flux (their blending differs with seeing and PSF)
            lim = (FS_MIN, FS_MAX) if ds.name.startswith("Gaia") else (0.0, np.inf)
            if c[0] <= 0 or not (lim[0] < fs < lim[1]):
                pen = 30.0 * (1 + min(abs(fs - np.clip(fs, *lim)), 10))
            out.append(np.r_[r[ds.keep], pen])
        return np.concatenate(out)

    def lnprob(self, p):
        t0, u0, tE, pn, pe = p
        if np.sign(u0) != self.sign or not (1 < tE < 5000 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 3):
            return -np.inf
        lp = -np.log(tE)
        for ds in self.sets:
            r, c = ds.resid_full(p)
            fs = c[0] / (c[0] + c[1]) if (c[0] + c[1]) != 0 else 99
            lim = (FS_MIN, FS_MAX) if ds.name.startswith("Gaia") else (0.0, np.inf)
            if c[0] <= 0 or not (lim[0] < fs < lim[1]):
                return -np.inf
            lp -= 0.5 * (r[ds.keep] ** 2).sum()
        return lp

    def chi2(self, p):
        return float(sum((ds.resid_full(p)[0][ds.keep] ** 2).sum() for ds in self.sets))


def astro_fit(a, geo, p, fs, e0):
    tm, _ = E.lens_template(a, geo, p, fs)
    c, cov, chi = E.wls(E.design(a, [tm]), a["w"], e0)
    return c[5], np.sqrt(cov[5, 5]), chi


def run(out_dir, sid, ztf_files, nwalk=32, nstep=int(os.environ.get("NSTEP", "3000"))):
    os.makedirs(out_dir, exist_ok=True)
    pre = os.path.join(out_dir, str(sid))
    ml = C.ml_table()
    row = ml.loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = row.t0par if np.isfinite(row.t0par) else row.paczynski2_tmax
    sets = [J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    if os.environ.get("GAIA_XP"):  # Gaia BP and RP epoch photometry as two more data sets (own source/blend fluxes)
        for band in ("bp", "rp"):
            x = U.load_photometry_band(path, band)
            if len(x["t"]) >= 20:
                sets.append(J.DS(f"Gaia_{band.upper()}", x["t"], x["f"], x["fe"], U.Geometry(x["t"], ra, dec, t0par)))
    for z in ztf_files:
        sets += J.load_ztf(z, ra, dec, t0par)
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    # common astrometric error scale from the no-lensing 5-parameter fit
    _, _, chi5 = E.wls(E.design(a), a["w"], e_ast)
    s_ast = np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5)))
    if os.environ.get("CALIB"):
        E.ERR_K = E.calib_k(a["g_mag"])
    e_res = e_ast * s_ast * E.ERR_K
    summary = dict(source_id=sid, datasets=[f"{d.name}({len(d.t)})" for d in sets], n_astro=len(a["t"]),
                   g=a["g_mag"], excess=a["excess"], astro_err_scale=s_ast, err_k=E.ERR_K,
                   gaia=dict(thetaE=row.paczynski3_einstein_radius, thetaE_err=row.paczynski3_einstein_radius_error,
                             tE=row.paczynski2_te, u0=row.paczynski2_u0, piEN=row.paczynski2_parallax_north,
                             piEE=row.paczynski2_parallax_east))
    branch_logZ = {}
    for sign, tag in ((1, "p"), (-1, "m")):
        for d in sets:
            d.scale, d.keep = 1.0, np.ones(len(d.t), bool)
        M = Model(sets, sign)
        b = M.fit(row.paczynski2_tmax, max(row.paczynski2_te, 5))
        if b is None or not np.isfinite(M.lnprob(b.x)):
            summary[tag] = dict(error="no physical photometric solution in this branch")
            continue
        J.rescale_and_clip(sets, b.x)
        b = M.fit(b.x[0], b.x[2])
        if not np.isfinite(M.lnprob(b.x)):
            summary[tag] = dict(error="no physical photometric solution after rescaling")
            continue
        chi2_map = M.chi2(b.x)
        # MCMC
        rng = np.random.default_rng(7)
        sc = np.abs(np.array([0.5, 0.005, 0.01 * b.x[2], 0.005, 0.005])) + 1e-6
        start, tries = [], 0
        while len(start) < nwalk and tries < 20000:
            q = b.x + rng.normal(0, sc)
            tries += 1
            if np.isfinite(M.lnprob(q)):
                start.append(q)
            elif tries % 100 == 0:
                sc *= 0.5
        while len(start) < nwalk:
            start.append(b.x + rng.normal(0, 1e-7, 5))
        smp = emcee.EnsembleSampler(nwalk, 5, M.lnprob)
        smp.run_mcmc(np.array(start), nstep, progress=False)
        ch = smp.get_chain(discard=nstep // 2, thin=10, flat=True)
        lp = smp.get_log_prob(discard=nstep // 2, thin=10, flat=True)
        np.save(f"{pre}_chain_{tag}.npy", ch)
        chi2_ph = -2 * (lp + np.log(ch[:, 2]))
        pmap = ch[np.argmax(lp)]
        fsG = float((lambda c: c[0] / (c[0] + c[1]))(sets[0].resid_full(pmap)[1]))
        fsG_c = min(fsG, 1.0)
        # astrometric battery along the MAP trajectory
        res, loo, z = E.astrometric_audit(a, geo, pmap, fsG_c)
        np.savetxt(f"{pre}_loo_{tag}.txt", loo, header="scan thetaE err t_mean n", fmt="%.5f")
        np.savetxt(f"{pre}_rot_{tag}.txt", z, fmt="%.4f")
        # direction posterior of the photometric trajectory
        alpha = np.degrees(np.arctan2(ch[:, 4], ch[:, 3]))
        alpha_map = np.degrees(np.arctan2(pmap[4], pmap[3]))
        dal = (alpha - alpha_map + 180) % 360 - 180
        # astrometry for every draw (same rescaled errors), joint weights
        th, sth, chi_a = [], [], []
        for p in ch:
            t_, s_, c_ = astro_fit(a, geo, p, fsG_c, e_res)
            th.append(t_), sth.append(s_), chi_a.append(c_)
        th, sth, chi_a = map(np.array, (th, sth, chi_a))
        # log of the theta_E >= 0 marginal likelihood (flat prior, up to a constant common to all draws)
        # chi_a is the chi2 at the best signed theta_E, so
        # int_0^inf exp(-chi2(theta)/2) dtheta = exp(-chi_a/2) * sqrt(2 pi) * sth * Phi(th/sth)
        logw = -0.5 * chi_a + np.log(sth) + stats.norm.logcdf(th / sth)
        wmax = logw.max()
        w = np.exp(logw - wmax)
        w /= w.sum()
        ess = 1 / (w ** 2).sum()
        rng = np.random.default_rng(11)
        idx = rng.choice(len(ch), 4000, p=w)
        lo = stats.norm.cdf(-th[idx] / sth[idx])
        uu = lo + rng.uniform(0, 1, len(idx)) * (1 - lo)
        thj = th[idx] + sth[idx] * stats.norm.ppf(np.clip(uu, 1e-12, 1 - 1e-12))
        pij = np.hypot(ch[idx, 3], ch[idx, 4])
        Mj = thj / (U.KAPPA * pij)
        # trajectory-conditional (unweighted) theta_E, with theta_E >= 0 imposed afterwards
        Mc = np.where(th > 0, th, np.nan) / (U.KAPPA * np.hypot(ch[:, 3], ch[:, 4]))
        q = lambda x, v=(2.3, 16, 50, 84, 97.7): [round(float(y), 4) for y in np.nanpercentile(x, v)]
        out = dict(
            phot=dict(chi2_map=chi2_map, npts=int(sum(d.keep.sum() for d in sets)),
                      err_scales={d.name: round(d.scale, 3) for d in sets}, acc=float(np.mean(smp.acceptance_fraction)),
                      t0=q(ch[:, 0], (16, 50, 84)), u0=q(ch[:, 1], (16, 50, 84)), tE=q(ch[:, 2], (16, 50, 84)),
                      piEN=q(ch[:, 3], (16, 50, 84)), piEE=q(ch[:, 4], (16, 50, 84)),
                      piE=q(np.hypot(ch[:, 3], ch[:, 4]), (16, 50, 84)), fsG_map=fsG,
                      fs_map={d.name: round(float((lambda c: c[0] / (c[0] + c[1]))(d.resid_full(pmap)[1])), 3)
                              for d in sets},
                      alpha_map_deg=alpha_map, alpha_spread_deg=q(dal, (16, 50, 84)),
                      pmap=[float(x) for x in pmap], t0par=float(t0par)),
            astro_map={k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()},
            draws=dict(z_median=float(np.median(th / sth)), frac_theta_pos=float(np.mean(th > 0)),
                       thetaE=q(th, (16, 50, 84))),
            joint=dict(ess=float(ess), thetaE=q(thj), piE=q(pij), M=q(Mj), P_M_gt3=float(np.mean(Mj > 3)),
                       P_M_gt5=float(np.mean(Mj > 5)), P_M_gt2=float(np.mean(Mj > 2)),
                       phot_penalty=float(np.sum(w * chi2_ph) - np.mean(chi2_ph)),
                       alpha_shift_deg=q(dal[idx], (16, 50, 84))),
            conditional=dict(M=q(Mc)),
        )
        branch_logZ[tag] = (-0.5 * chi2_ph.min(), wmax + np.log(np.mean(np.exp(logw - wmax))))
        summary[tag] = out
        print(f"--- {sid} branch {tag} ---\n" + json.dumps(out, indent=1), flush=True)
    if len(branch_logZ) == 2:
        # branch probabilities: photometric best-fit likelihood x mean astrometric weight (Occam factors ignored)
        lz = {k: v[0] + v[1] for k, v in branch_logZ.items()}
        m = max(lz.values())
        pr = {k: float(np.exp(v - m)) for k, v in lz.items()}
        s = sum(pr.values())
        summary["branch_prob"] = {k: v / s for k, v in pr.items()}
        summary["branch_prob_phot_only"] = (lambda d: {k: v / sum(d.values()) for k, v in d.items()})(
            {k: float(np.exp(v[0] - max(x[0] for x in branch_logZ.values()))) for k, v in branch_logZ.items()})
    with open(f"{pre}.json", "w") as f:
        json.dump(summary, f, indent=1, default=float)
    print("branch probabilities:", summary.get("branch_prob"), summary.get("branch_prob_phot_only"))


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), sys.argv[3:])
