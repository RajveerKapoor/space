"""Transit-by-transit test of Gaia DR4's astrometric Einstein radii for its eleven black-hole-range dark lenses.

Gaia DR4 Table 15.7 lists 36 "highly tentative" dark lenses, eleven of them with black-hole masses. Their masses
use the Level-3 theta_E, a linear fit to the along-scan (AL) epoch astrometry with Gaia's Level-2 photometric
trajectory held fixed. For OGLE-2015-BLG-0142 that kind of fit rested on two transits that are also photometric
outliers (rk-3/paper). This script repeats the check for all eleven lenses, from the DR4 epoch astrometry and
photometry in gaia-dr4-epoch/ (Bhumi / Flatiron mirror HDF5, one file per source):

  0. orientation: refit along Gaia's own Level-2 trajectory with each of the four mirror orientations and adopt
     the one that reproduces Gaia's signed Level-3 values (one does, for 10 of 11); used for everything below;
  A. Gaia's number transit by transit: leave one visit out (a visit = transits with no gap > 0.2 d), Student-t fit;
  B. my G-band parallax refit (dr4_ml_fit.fit, no blending and free blending; a chain stuck at a bound is not used);
  C. theta_E along my trajectory, with and without "suspect" transits (Gaia-flagged blended or multi-peaked, or a
     > 3 sigma G-flux outlier from the light-curve model: the OGLE-2015-BLG-0142 failure mode);
  D. posteriors over the photometric chain, M = theta_E / (kappa pi_E), negative theta_E counted as M = 0.

usage: python dr4_ml_lens_scan.py h5_dir out_dir [ndraw]
"""
import glob
import os
import sys

import h5py
import numpy as np
import pandas as pd

import dr4_ml_astro as A
import dr4_ml_fit as M

NAMES = {1863548552693642496: "Arawnisia", 4048864055145726976: "Yamisia", 6727552728557265536: "Osirysia",
         4274948109837878528: "Tuonysia", 4117363771228134400: "Tartarysia", 4061907492762646912: "Oyasia",
         5864390372320262144: "Erebysia", 5866151549352731648: "Ereshkysia", 5961538886031060480: "Hadysia",
         4511290951726598656: "Izanamisia", 4258874624245218304: "Donnisia"}
CONVS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
NS_PER_DAY = 86400e9


def load_h5(path):
    """Per-transit AL positions (CCD-averaged, same cuts as dr4_ml_astro.load_transits) and the G photometry."""
    with h5py.File(path, "r") as f:
        a = {k: f["timeseries/epoch_astrometry"][k][...] for k in f["timeseries/epoch_astrometry"]}
        p = {k: f["timeseries/epoch_photometry"][k][...] for k in f["timeseries/epoch_photometry"]
             if f["timeseries/epoch_photometry"][k].ndim == 1}
        sid = int(f.attrs["source_id"])
    rows = []
    for i in range(len(a["transit_id"])):
        w, e = a["centroid_pos_al"][i].astype(float), a["centroid_pos_error_al"][i].astype(float)
        ok = a["used_by_agis_al"][i].astype(bool) & np.isfinite(w) & np.isfinite(e) & (e > 0)
        if ok.sum() < 3:
            continue
        wt = 1 / e[ok] ** 2
        t = (a["obs_time_tcb"][i][ok].astype(float) + float(a["obs_time_bary_corr"][i])) / NS_PER_DAY
        rows.append(dict(t=t.mean(), w=(wt * w[ok]).sum() / wt.sum(), e=1 / np.sqrt(wt.sum()),
                         psi=np.radians(np.mean(a["scan_pos_angle"][i][ok])), fal=float(a["parallax_factor_al"][i]),
                         excess=float(a["agis_source_excess_noise"][i]), transit_id=int(a["transit_id"][i]),
                         n_ccd=int(ok.sum()), g_transit=float(a["g_mag"][i]), blended=bool(a["blended"][i]),
                         multipeak=bool(a["multipeak"][i])))
    tr = pd.DataFrame(rows).sort_values("t").reset_index(drop=True)
    ph = pd.DataFrame(p)
    return sid, tr, ph


def scans(t):
    s = np.zeros(len(t), int)
    s[1:] = np.cumsum(np.diff(t) > 0.2)
    return s


def fit(tr, e, sel, p, conv, proto, robust=False):
    X = A.design(tr, A.shift_dir(tr, proto, p, conv))[sel]
    y, ee = tr.w.values[sel], e[sel]
    c, cov, chi = A.wls(X, y, ee)
    if robust:
        for _ in range(50):
            wgt = 5 / (4 + ((y - X @ c) / ee) ** 2)
            c, cov, chi = A.wls(X, y, ee / np.sqrt(wgt))
    c0, _, chi0 = A.wls(A.design(tr)[sel], y, ee)
    return c[5], np.sqrt(cov[5, 5]), chi0 - chi, chi, c


def phot_outliers(sid, ph, p, t0par, blend):
    """|G flux residual| > 3 robust sigma from the photometric model at trajectory p; returns flagged transit_ids."""
    d = ph[ph.g_flux.notna() & ph.g_flux_error.notna() & (ph.g_flux > 0) & (ph.g_flux_error > 0)]
    ev = M.Event(sid, d.g_obs_time.values, d.g_flux.values, d.g_flux_error.values, t0par, blend)
    A_ = ev.mag(p)
    fs, fb = ev.fluxes(A_)
    r = (ev.f - fs * A_ - fb) / ev.fe
    s = max(1.0, 1.4826 * np.median(np.abs(r - np.median(r))))
    return set(d.transit_id.values[np.abs(r) > 3 * s].astype(np.int64)), s


def gaia_traj(row, sid):
    """Gaia's Level-2 trajectory; paczynski2_t0_parallax is HJD - 2450000, the chain uses Gaia days (JD - 2455197.5)."""
    t0g = row.paczynski2_t0_parallax - 5197.5
    proto = lambda t: M.Event(sid, t, np.ones_like(t), np.ones_like(t), t0g, False)
    p = np.array([row.paczynski2_tmax, row.paczynski2_u0, np.log(max(row.paczynski2_te, 1)),
                  row.paczynski2_parallax_north, row.paczynski2_parallax_east])
    return p, proto


def load_all(h5_dir):
    ml = pd.read_csv(M.ML_TABLE).set_index("source_id")
    ev = []
    for path in sorted(glob.glob(os.path.join(h5_dir, "*.h5"))):
        sid, tr, ph = load_h5(path)
        ev.append(dict(sid=sid, name=NAMES.get(sid, str(sid)), tr=tr, ph=ph, row=ml.loc[sid],
                       e=np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2), sc=scans(tr.t.values)))
    return ev


def calibrate(ev, log):
    """Which orientation convention reproduces Gaia's signed Level-3 theta_E along Gaia's own trajectory?"""
    score = {cv: 0.0 for cv in CONVS}
    log("Step 0: theta_E along Gaia's Level-2 trajectory, per convention, vs Gaia's signed Level-3 value (mas)")
    for d in ev:
        p, proto = gaia_traj(d["row"], d["sid"])
        r = {cv: fit(d["tr"], d["e"], np.ones(len(d["tr"]), bool), p, cv, proto) for cv in CONVS}
        L3, s3 = d["row"].paczynski3_einstein_radius, d["row"].paczynski3_einstein_radius_error
        for cv in CONVS:
            score[cv] += ((r[cv][0] - L3) / np.hypot(r[cv][1], s3)) ** 2
        d["gaia"] = r
        log(f"  {d['name']:11s} L3 {L3:+.2f}+-{s3:.2f} | " + " ".join(f"{cv}: {r[cv][0]:+.2f}+-{r[cv][1]:.2f}" for cv in CONVS))
    cv = min(CONVS, key=lambda k: score[k])
    log("  chi2 of agreement with Level 3: " + ", ".join(f"{k}: {score[k]:.1f}" for k in CONVS) + f"  -> adopt {cv}")
    return cv


def jackknife(tr, e, sc, p, cv, proto):
    jk = np.array([fit(tr, e, sc != s, p, cv, proto)[:3] for s in range(sc.max() + 1)])
    return jk


def analyse(d, cv, out_dir, ndraw=400, log=print):
    sid, tr, ph, row, e, sc, name = d["sid"], d["tr"], d["ph"], d["row"], d["e"], d["sc"], d["name"]
    allsel = np.ones(len(tr), bool)
    c0, _, chi0 = A.wls(A.design(tr), tr.w.values, e)
    L3, s3 = row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error
    log(f"\n=== {name} (Gaia DR4 {sid}) ===")
    log(f"{len(tr)} transits in {sc.max() + 1} scans; 5-parameter chi2 = {chi0:.1f}/{len(tr) - 5}; "
        f"Gaia Level 3: theta_E = {L3:+.3f} +- {s3:.3f} mas")
    out = dict(name=name, source_id=sid, n_transits=len(tr), n_scans=int(sc.max() + 1), chi2_5par=chi0,
               dof_5par=len(tr) - 5, thetaE_L3=L3, thetaE_L3_err=s3,
               piE_gaia=float(np.hypot(row.paczynski2_parallax_north, row.paczynski2_parallax_east)),
               M_gaia=L3 / (M.KAPPA * np.hypot(row.paczynski2_parallax_north, row.paczynski2_parallax_east)))

    # A. Gaia's own number, transit by transit (Gaia's trajectory, adopted convention)
    pg, protog = gaia_traj(row, sid)
    g = d["gaia"][cv]
    jk = jackknife(tr, e, sc, pg, cv, protog)
    k = int(np.argmax(np.abs(jk[:, 0] - g[0]) / g[1]))
    rb = fit(tr, e, allsel, pg, cv, protog, robust=True)
    log(f"A. Gaia trajectory: theta_E {g[0]:+.2f} +- {g[1]:.2f} (dchi2 {g[2]:.1f}); leave-one-scan-out "
        f"{jk[:, 0].min():+.2f} to {jk[:, 0].max():+.2f} (largest shift {abs(jk[k, 0] - g[0]) / g[1]:.1f} sigma, scan at "
        f"HJD {tr.t.values[sc == k].mean() + M.JD0:.1f}); Student-t {rb[0]:+.2f} +- {rb[1]:.2f}")
    out.update(g_thetaE=g[0], g_err=g[1], g_dchi2=g[2], g_jk_min=jk[:, 0].min(), g_jk_max=jk[:, 0].max(),
               g_jk_maxshift_sigma=abs(jk[k, 0] - g[0]) / g[1], g_jk_maxshift_hjd=tr.t.values[sc == k].mean() + M.JD0,
               g_robust=rb[0], g_robust_err=rb[1])

    # B. my photometric refit, chain kept
    os.makedirs(M.CACHE, exist_ok=True)
    ph.to_csv(os.path.join(M.CACHE, f"{sid}.csv"), index=False)
    os.environ["ML_CHAIN_DIR"] = out_dir
    for blend in (False, True):
        tag = "blend" if blend else "noblend"
        r = M.fit(sid, row, blend=blend)
        ch = np.load(os.path.join(out_dir, f"chain_{sid}_{tag}.npy"))
        ok = bool(np.all(ch.std(0) > 0) and np.all(np.abs(np.median(ch, 0)[[1, 3, 4]]) < 2.9))
        log(f"B. G refit ({tag}): n = {r['n']}, chi2/dof = {r['red_chi2']:.2f}, tE = {r['tE_50']:.1f} d, "
            f"pi_E = {r['piE_50']:.3f} ({r['piE_16']:.3f}-{r['piE_84']:.3f}), fs = {r['fs_best']:.2f}"
            + ("" if ok else "  [chain stuck at a bound: not used]"))
        out.update({f"{tag}_ok": ok, f"{tag}_piE50": r["piE_50"], f"{tag}_piE16": r["piE_16"],
                    f"{tag}_piE84": r["piE_84"], f"{tag}_redchi2": r["red_chi2"], f"{tag}_tE50": r["tE_50"],
                    f"{tag}_fs": r["fs_best"]})
        if not ok:
            continue
        pbest = np.median(ch, axis=0)
        proto = lambda t: M.Event(sid, t, np.ones_like(t), np.ones_like(t), row.paczynski2_tmax, False)
        flagged, psig = phot_outliers(sid, ph, pbest, row.paczynski2_tmax, blend)
        suspect = tr.blended.values | tr.multipeak.values | tr.transit_id.isin(flagged).values
        clean = ~suspect
        a_ = fit(tr, e, allsel, pbest, cv, proto)
        c_ = fit(tr, e, clean, pbest, cv, proto)
        jk = jackknife(tr, e, sc, pbest, cv, proto)
        k = int(np.argmax(np.abs(jk[:, 0] - a_[0]) / a_[1]))
        log(f"C. [{tag}] my trajectory: theta_E {a_[0]:+.2f} +- {a_[1]:.2f} (dchi2 {a_[2]:.1f}); without "
            f"{suspect.sum()} suspect transits (blended {tr.blended.sum()}, multipeak {tr.multipeak.sum()}, "
            f"G outliers {tr.transit_id.isin(flagged).sum()}) {c_[0]:+.2f} +- {c_[1]:.2f}; leave-one-scan-out "
            f"{jk[:, 0].min():+.2f} to {jk[:, 0].max():+.2f} (largest shift {abs(jk[k, 0] - a_[0]) / a_[1]:.1f} sigma)")
        rng = np.random.default_rng(3)
        th, thc, piE = [], [], []
        for kk in rng.choice(len(ch), ndraw, replace=False):
            p = ch[kk]
            piE.append(np.hypot(p[3], p[4]))
            for lst, sel in ((th, allsel), (thc, clean)):
                t_, s_, _, chi, _ = fit(tr, e, sel, p, cv, proto)
                lst.append(rng.normal(t_, s_ * np.sqrt(max(1.0, chi / (sel.sum() - 6)))))
        piE = np.array(piE)
        q = lambda x, pp: float(np.percentile(x, pp))
        for lab, t_ in (("all", th), ("clean", thc)):
            t_ = np.array(t_)
            Ms = np.where(t_ > 0, t_ / (M.KAPPA * piE), 0.0)
            out.update({f"{tag}_{lab}_thetaE16": q(t_, 16), f"{tag}_{lab}_thetaE50": q(t_, 50),
                        f"{tag}_{lab}_thetaE84": q(t_, 84), f"{tag}_{lab}_Ppos": float(np.mean(t_ > 0)),
                        f"{tag}_{lab}_M16": q(Ms, 16), f"{tag}_{lab}_M50": q(Ms, 50), f"{tag}_{lab}_M84": q(Ms, 84),
                        f"{tag}_{lab}_PM3": float(np.mean(Ms > 3)), f"{tag}_{lab}_PM2": float(np.mean(Ms > 2))})
            log(f"D. [{tag}] {lab:5s}: theta_E {q(t_, 16):+.2f}/{q(t_, 50):+.2f}/{q(t_, 84):+.2f} mas, "
                f"P(theta_E>0) {np.mean(t_ > 0):.2f}; M {q(Ms, 16):.2f}/{q(Ms, 50):.2f}/{q(Ms, 84):.2f} Msun, "
                f"P(M>2) {np.mean(Ms > 2):.2f}, P(M>3) {np.mean(Ms > 3):.2f}")
        out.update({f"{tag}_n_suspect": int(suspect.sum()), f"{tag}_thetaE_all": a_[0], f"{tag}_thetaE_all_err": a_[1],
                    f"{tag}_dchi2_all": a_[2], f"{tag}_thetaE_clean": c_[0], f"{tag}_thetaE_clean_err": c_[1],
                    f"{tag}_jk_min": jk[:, 0].min(), f"{tag}_jk_max": jk[:, 0].max(),
                    f"{tag}_jk_maxshift_sigma": abs(jk[k, 0] - a_[0]) / a_[1]})
    return out


def main(h5_dir, out_dir, ndraw=400):
    os.makedirs(out_dir, exist_ok=True)
    logf = open(os.path.join(out_dir, "lens_scan.log"), "w")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n")

    ev = load_all(h5_dir)
    cv = calibrate(ev, log)
    rows = [analyse(d, cv, out_dir, ndraw, log) for d in ev]
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "lens_scan_summary.csv"), index=False)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 400)
