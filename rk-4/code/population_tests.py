"""Population tests of Gaia DR4 astrometric Einstein radii (input: population_audit.py output).

1. Mirror (sign) test. A physical theta_E is positive. Gaia chose, per event, the u0 branch with the better
   astrometric fit (or the one with theta_E > 0), which pushes the catalogue towards positive values. Here each
   event is counted in BOTH u0 branches (weight 1/2 each): the templates are fixed by photometry alone, so noise is
   symmetric in each, and N(z < -k) estimates the number of spurious events with z > k.
2. Direction test. For each event and branch, z(phi) is theta_E/sigma for the trajectory rotated by phi on the sky.
   A lens deflects along its own trajectory, so real signals peak at phi ~ 0; systematics peak anywhere.
3. Catalogue comparison: Gaia's quoted significance vs this work's, and Gaia's own negative values.

usage: python population_tests.py population.csv out_prefix
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats

PHI = np.arange(0, 360, 10)
warnings.simplefilter("ignore", pd.errors.PerformanceWarning)


def zrot(d, tag):
    return d[[f"zrot{tag}_{p:03d}" for p in PHI]].values


def main(pop, out):
    d = pd.read_csv(pop)
    d = d[d.thetaE.notna()].copy()
    # empirical error-scale calibration k(G) (calib_errors.py): every error and every z is rescaled by it
    import event_audit as E
    if os.environ.get("CALIB_GZ"):  # robustness check: k(G, catalogued |z|) from calib_gz.py
        from calib_gz import calib_k_gz
        zc = (d.gaia_thetaE / d.gaia_thetaE_err).values
        d["err_k"] = [calib_k_gz(g, z, os.environ["CALIB_GZ"]) for g, z in zip(d.g, zc)]
    else:
        d["err_k"] = [E.calib_k(g) for g in d.g]
    for tag in ("", "_flip"):
        for c in ("thetaE_err", "thetaE_t_err", "thetaE_blendshift_err", "loo_min_err"):
            d[c + tag] = d[c + tag] * d.err_k
        for c in ("z_phys", "z_rot_best", "z_rot_rms", "z_rot_resid_rms"):
            d[c + tag] = d[c + tag] / d.err_k
        for p in PHI:
            d[f"zrot{tag}_{p:03d}"] = d[f"zrot{tag}_{p:03d}"] / d.err_k
    L = []
    say = lambda s="": (print(s), L.append(s))
    defined = ~d.get("piE_zero", pd.Series(False, index=d.index)).fillna(False).astype(bool)
    dd = d[defined]
    say(f"events with epoch astrometry: {len(d)}; with a Gaia trajectory direction (pi_E != 0): {len(dd)}; "
        f"pi_E = 0 (direction-free only): {(~defined).sum()}")

    # ---------------- 1. mirror test
    z1 = (dd.thetaE / dd.thetaE_err).values
    z2 = (dd.thetaE_flip / dd.thetaE_err_flip).values
    zg = (dd.gaia_thetaE / dd.gaia_thetaE_err).replace([np.inf, -np.inf], np.nan).values
    rows = []
    for k in (2, 3, 4, 5, 7, 10):
        both_pos = 0.5 * ((z1 > k).sum() + (z2 > k).sum())
        both_neg = 0.5 * ((z1 < -k).sum() + (z2 < -k).sum())
        rows.append(dict(k=k,
                         gaia_cat_pos=int(np.nansum(zg > k)), gaia_cat_neg=int(np.nansum(zg < -k)),
                         gaia_branch_pos=int((z1 > k).sum()), gaia_branch_neg=int((z1 < -k).sum()),
                         both_pos=both_pos, both_neg=both_neg,
                         spurious_frac=round(both_neg / both_pos, 3) if both_pos else np.nan,
                         gauss_expect=round(len(dd) * stats.norm.sf(k), 2)))
    T = pd.DataFrame(rows)
    say("\n[1] Mirror test (z = theta_E / sigma, sigma = formal (+) excess noise, rescaled to chi2/dof = 1)")
    say(T.to_string(index=False))
    # empirical error scale from the negative side of the unbiased (both-branch) distribution
    zb = np.r_[z1, z2]
    s_emp = float(np.median(-zb[zb < 0]) / 0.6745)
    say(f"    empirical error scale (negative half vs half-normal): s = {s_emp:.2f}")
    # how the Gaia branch choice favours positive theta_E
    sel_pos = np.mean(z1 > 0)
    flip_pos = np.mean(z2 > 0)
    say(f"    fraction positive: Gaia's chosen branch {sel_pos:.3f}, other branch {flip_pos:.3f}")

    # ---------------- 2. direction test
    say("\n[2] Direction test: rotation angle of the strongest signal, for direction-free z_max > k")
    for k in (4, 5, 7):
        for tag, name in (("", "Gaia branch"), ("_flip", "other branch")):
            Z = zrot(dd, tag)
            zmax = Z.max(1)
            phi = PHI[Z.argmax(1)]
            phi = (phi + 180) % 360 - 180
            m = zmax > k
            n = m.sum()
            if n == 0:
                continue
            near = np.mean(np.abs(phi[m]) <= 30)
            opp = np.mean(np.abs(phi[m]) >= 150)
            say(f"    k={k} {name:12s}: n={n:4d}; |phi|<=30: {near:.2f} (uniform 0.17); |phi|>=150: {opp:.2f}")
    # combined: per event, best branch by direction-free z
    Zg, Zf = zrot(dd, ""), zrot(dd, "_flip")
    zmax = np.maximum(Zg.max(1), Zf.max(1))
    phi = np.where(Zg.max(1) >= Zf.max(1), PHI[Zg.argmax(1)], PHI[Zf.argmax(1)])
    phi = (phi + 180) % 360 - 180
    d.loc[dd.index, "zmax_dirfree"] = zmax
    d.loc[dd.index, "phi_best"] = phi
    # pi_E = 0 events: direction-free significance only
    if (~defined).any():
        Zz = zrot(d[~defined], "")
        d.loc[~defined, "zmax_dirfree"] = np.maximum(Zz.max(1), zrot(d[~defined], "_flip").max(1))

    # ---------------- 2b. combined direction test with control windows
    say("\n[2b] Combined (best of both branches) direction test; control windows centred at 90, 180, 270 deg")
    phic = d.loc[dd.index, "phi_best"].values
    for k in (3, 4, 5, 7, 10):
        m = zmax > k
        sig = np.sum(m & (np.abs(phic) <= 30))
        ctrl = [np.sum(m & (np.abs(((phic - c) + 180) % 360 - 180) <= 30)) for c in (90, 180, 270)]
        spur = np.mean(ctrl)
        say(f"    z_max > {k:2d}: n={m.sum():4d}; in |phi|<=30: {sig:4d}; control mean {spur:5.1f} "
            f"({ctrl}); excess (real, direction-consistent) {sig - spur:6.1f}; purity {1 - spur / max(sig, 1):.2f}")
    # ---------------- 4. verified catalogue
    say("\n[4] Verified sample: in a branch, z(0) > 4, Student-t z > 3.5, leave-one-scan-out z_min > 3, "
        "blend-shift z > 3, peak within 30 deg, rotation residual rms < 2")
    ver = []
    for tag, name in (("", "gaia"), ("_flip", "flip")):
        e = dd["thetaE_err" + tag]
        ph = ((dd["phi_rot_best" + tag] + 180) % 360) - 180
        ok = ((dd["thetaE" + tag] / e > 4) & (dd["thetaE_t" + tag] / dd["thetaE_t_err" + tag] > 3.5)
              & (dd["loo_min" + tag] / e > 3)
              & (dd["thetaE_blendshift" + tag] / dd["thetaE_blendshift_err" + tag] > 3)
              & (ph.abs() <= 30) & (dd["z_rot_resid_rms" + tag] < 2))
        d.loc[dd.index, "verified_" + name] = ok
        say(f"    {name} branch: {ok.sum()}")
    vg = d.get("verified_gaia", False).fillna(False).astype(bool)
    vf = d.get("verified_flip", False).fillna(False).astype(bool)
    d["verified"] = vg | vf
    say(f"    either branch: {d.verified.sum()} events (both: {(vg & vf).sum()}); "
        f"Gaia catalogue z > 5 among them: {(d.verified & (d.gaia_thetaE / d.gaia_thetaE_err > 5)).sum()}")
    zcat = d.gaia_thetaE / d.gaia_thetaE_err
    say(f"    Gaia catalogue z > 5 (events with a direction): {(zcat[dd.index] > 5).sum()}; verified fraction "
        f"{(d.verified & (zcat > 5))[dd.index].sum() / max((zcat[dd.index] > 5).sum(), 1):.2f}")
    # pi_E = 0 events: direction-free significance
    if (~defined).any():
        zf = d.loc[~defined, "zmax_dirfree"]
        say(f"\n[5] pi_E = 0 events ({(~defined).sum()}): direction-free z_max > 5: {(zf > 5).sum()}, > 7: {(zf > 7).sum()} "
            f"(no trajectory direction, so no direction test and no mass)")
    say("\n[3] Gaia catalogue significance vs this work (events with a direction, Gaia's branch)")
    for k in (3, 5):
        m = zg > k
        say(f"    Gaia z > {k}: {m.sum()}; this work (Gaia's own trajectory and branch) z > {k}: {(z1[m] > k).sum()}, "
            f"z < 2: {(z1[m] < 2).sum()}")
    say(f"    Gaia catalogue negative theta_E (all events): {(d.gaia_thetaE < 0).sum()} of {len(d)}; "
        f"median |z| of those: {np.nanmedian(np.abs(d.gaia_thetaE / d.gaia_thetaE_err)[d.gaia_thetaE < 0]):.1f}")
    ratio = (dd.thetaE_err / dd.gaia_thetaE_err).replace([np.inf, -np.inf], np.nan)
    say(f"    median error ratio (this work / Gaia): {np.nanmedian(ratio):.2f}; 84th pct {np.nanpercentile(ratio, 84):.2f}")
    open(out + "_summary.txt", "w").write("\n".join(L) + "\n")
    T.to_csv(out + "_mirror.csv", index=False)
    d.to_csv(out + "_table.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
