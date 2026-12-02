"""Robustness of a free-period orbit fit to sparse DR4 epoch RVs.

(1) Jackknife: refit with each epoch left out; report the spread of P, K, e and f(M).
(2) Shuffle test: refit the same RV values randomly reassigned to the observation times; the fraction of shuffles
    whose best fit reaches the real fit's chi2 improvement (chi2_const - chi2_kep) is an empirical false-alarm
    probability for "a Keplerian this good arises from this sampling and these values by chance".
usage: python dr4_robust.py source_id [n_shuffle]
"""
import sys

import numpy as np

from dr4_epoch import clean, fetch_rvs, fit_orbit, mass_function


def main(sid, nshuf=200, seed=5):
    ep = fetch_rvs([sid])
    c = clean(ep)
    if len(c) < 8:
        c = clean(ep, lenient=True)
    t, v, e = c.obs_time_rv.values, c.radial_velocity.values, c.radial_velocity_error.values
    r = fit_orbit(t, v, e, 0.2, 3000)
    f0 = mass_function(r["P"], r["K"], r["e"])
    print(f"{sid}: n={len(t)} span={t.max()-t.min():.0f} d  P={r['P']:.4f} K={r['K']:.1f} e={r['e']:.3f} "
          f"red_chi2={r['red_chi2']:.2f} dchi2={r['dchi2']:.0f} f(M)={f0:.3f}  alias P={r['P_alt']:.4f}")
    print("   epochs (t, RV, err):", "; ".join(f"{a:.2f},{b:.1f},{c_:.1f}" for a, b, c_ in zip(t, v, e)))
    jk = []
    for k in range(len(t)):
        m = np.ones(len(t), bool); m[k] = False
        q = fit_orbit(t[m], v[m], e[m], 0.2, 3000)
        jk.append((q["P"], q["K"], q["e"], mass_function(q["P"], q["K"], q["e"])))
    jk = np.array(jk)
    same = np.abs(jk[:, 0] / r["P"] - 1) < 0.02
    print(f"   jackknife: period kept in {same.sum()}/{len(t)}; f(M) range {jk[:,3].min():.3f}-{jk[:,3].max():.3f}; "
          f"periods seen {sorted(set(np.round(jk[:,0],2)))[:8]}")
    rng = np.random.default_rng(seed)
    better = 0
    for _ in range(nshuf):
        p = rng.permutation(len(t))
        q = fit_orbit(t, v[p], e[p], 0.2, 3000)
        better += q["dchi2"] >= r["dchi2"]
    print(f"   shuffle FAP: {better}/{nshuf}")


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 200)
