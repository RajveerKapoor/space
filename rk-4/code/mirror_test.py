"""Mirror test of Gaia DR4 astrometric Einstein radii.

A physical theta_E is positive (ulens.py; validate_conventions.py), and Gaia's catalogue values follow the same sign
convention (gaia_l3_repro.py). Noise and systematics are symmetric in sign, so for any threshold k the number of
events with theta_E/sigma < -k estimates how many of those with theta_E/sigma > +k are spurious.

Also: the error-scale factor s at which the negative half of z/s matches a unit half-normal, and the effect of the
transit-level robustness tests (leave-one-scan-out, rotation null test) on the positive tail.

usage: python mirror_test.py population.csv out_prefix
"""
import sys

import numpy as np
import pandas as pd
from scipy import stats

import common as C


def tail_table(z, ks=(1, 2, 3, 4, 5, 7, 10)):
    rows = []
    for k in ks:
        npos, nneg = int((z > k).sum()), int((z < -k).sum())
        exp_gauss = len(z) * stats.norm.sf(k)
        rows.append(dict(k=k, n_pos=npos, n_neg=nneg, gauss_expect_each=round(exp_gauss, 1),
                         est_spurious_frac=round(nneg / npos, 3) if npos else np.nan,
                         est_real=npos - nneg))
    return pd.DataFrame(rows)


def error_scale(z):
    """Scale s so that the negative side of z/s is a unit half-normal (median-matching, robust)."""
    neg = -z[z < 0]
    # for a half-normal, median = 0.6745; positives contain the signal, so only the negative side is used
    return float(np.median(neg) / 0.6745), int(len(neg))


def main(pop_csv, out):
    d = pd.read_csv(pop_csv)
    ml = C.ml_table()
    d = d[d.thetaE.notna()].copy()
    d["piE_gaia"] = d.piE
    d = d[d.piE_gaia > 0]
    lines = []
    def say(s=""):
        print(s)
        lines.append(s)
    say(f"Events with epoch astrometry and a defined Gaia trajectory (pi_E != 0): {len(d)}")
    zg = (d.gaia_thetaE / d.gaia_thetaE_err).replace([np.inf, -np.inf], np.nan).dropna()
    zg = zg[d.loc[zg.index, "gaia_thetaE"] != 0]
    say("\n[A] Gaia catalogue values, catalogue errors:")
    say(tail_table(zg).to_string(index=False))
    s, n = error_scale(zg.values)
    say(f"    error scale from the negative tail: s = {s:.2f} (n = {n})")
    zr = d.z_raw
    say("\n[B] This work, Gaia's trajectory, formal (+) excess-noise errors (no chi2 rescaling):")
    say(tail_table(zr).to_string(index=False))
    s2, n2 = error_scale(zr.values)
    say(f"    error scale from the negative tail: s = {s2:.2f} (n = {n2})")
    z = d.thetaE / d.thetaE_err
    say("\n[C] This work, errors rescaled to chi2/dof = 1:")
    say(tail_table(z).to_string(index=False))
    s3, n3 = error_scale(z.values)
    say(f"    error scale from the negative tail: s = {s3:.2f} (n = {n3})")
    zc = z / s3
    say(f"\n[D] [C] divided by the empirical scale s = {s3:.2f}:")
    say(tail_table(zc).to_string(index=False))
    # robustness filters on the positive tail
    loo_z = d.loo_min / d.loo_min_err
    rot_ok = d.z_rot_resid_rms < 2.0
    robust = (loo_z > 3) & rot_ok
    say("\n[E] Leave-one-scan-out and rotation tests ([C] errors):")
    for k in (3, 5):
        pos = z > k
        neg = z < -k
        say(f"    z > {k}: {pos.sum()}; surviving LOO (min over scans z > 3) and rotation residual rms < 2: "
            f"{(pos & robust).sum()}  |  mirror: z < -{k}: {neg.sum()}, of which LOO-stable (z < -3 without any one scan): "
            f"{(neg & (d.loo_max / d.loo_min_err < -3)).sum()}")
    say("\n[F] Gaia catalogue z vs this work's z (rescaled errors), for Gaia z > 3:")
    m = zg.reindex(d.index)
    sel = m > 3
    say(f"    {sel.sum()} events; this work z > 3: {(z[sel] > 3).sum()}, 1 < z <= 3: {((z[sel] > 1) & (z[sel] <= 3)).sum()}, "
        f"z <= 1: {(z[sel] <= 1).sum()}")
    say(f"    median ratio of errors (this work / Gaia): {np.nanmedian(d.thetaE_err[sel] / d.gaia_thetaE_err[sel]):.2f}")
    open(out + "_summary.txt", "w").write("\n".join(lines) + "\n")
    d.assign(z=z, z_gaia=m, loo_z=loo_z, robust=robust).to_csv(out + "_table.csv", index=False)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
