"""OGLE-2015-BLG-0142: orientation check and theta_E from the Gaia DR4 epoch file (Bhumi / Flatiron mirror).

Along Gaia's Level-2 trajectory, which orientation convention reproduces the signed Level-3 theta_E? Then theta_E
with the calibrated convention (-1,-1) (and (-1,1) for comparison) along the KMTNet+Gaia parallax chains, with all
transits and without the two 2018-10-01 transits.

usage: python dr4_ml_ob150142_orient.py
"""
import os, sys
import numpy as np, pandas as pd
import dr4_ml_lens_scan as LS, dr4_ml_astro as A, dr4_ml_fit as M
HERE = os.path.dirname(os.path.abspath(__file__))
H5 = os.path.join(HERE, "../../gaia-dr4-epoch/3-OGLE-2015-BLG-0142_4042386316815947648.h5")
R = os.path.join(HERE, "../results/blackhole/dr4/microlensing/")
sid, tr, ph = LS.load_h5(H5)
row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[sid]
e = np.sqrt(tr.e.values**2 + tr.excess.values**2)
print(sid, len(tr), "transits; scans", LS.scans(tr.t.values).max()+1)
print("L3", row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, "flag_neg", row.get("paczynski3_flag_negative"))
print("L2 u0", row.paczynski2_u0, "piE", row.paczynski2_parallax_north, row.paczynski2_parallax_east, "tE", row.paczynski2_te)
p, proto = LS.gaia_traj(row, sid)
allsel = np.ones(len(tr), bool)
for cv in LS.CONVS:
    r = LS.fit(tr, e, allsel, p, cv, proto)
    print("Gaia traj", cv, f"{r[0]:+.2f}+-{r[1]:.2f} dchi2 {r[2]:.1f}")
T_SUS = 2458395.6 - 2455197.5
sus = np.abs(tr.t.values - T_SUS) < 1.0
print("suspect transits", sus.sum(), tr.t.values[sus])
t0par = row.paczynski2_tmax
proto2 = lambda t: M.Event(sid, t, np.ones_like(t), np.ones_like(t), t0par, False)
for name in ["pysis2016", "combined", "split"]:
    ch = np.load(R + f"OB150142_kmtdia_{name}_chain0.npy")
    if ch.ndim == 3: ch = ch.reshape(-1, ch.shape[-1])
    rng = np.random.default_rng(5)
    q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(2)
    for lab, sel in (("all", allsel), ("clean", ~sus)):
        out = {}
        for cv in ((-1, -1), (-1, 1)):
            th, pi, best = [], [], []
            for k in rng.choice(len(ch), 300, replace=False):
                r = LS.fit(tr, e, sel, ch[k], cv, proto2)
                s = r[1]*np.sqrt(max(1, r[3]/(sel.sum()-6)))
                th.append(rng.normal(r[0], s, 10)); pi.append(np.full(10, np.hypot(ch[k,3], ch[k,4]))); best.append(r[0])
            th, pi = np.concatenate(th), np.concatenate(pi)
            Mm = np.where(th > 0, th/(8.144*pi), 0)
            print(f"{name} {lab} {cv}: thetaE {q(th)} median-of-fits {np.median(best):+.2f}  P(th>0) {np.mean(th>0):.2f}  M95 {np.percentile(Mm,95):.2f} P(M>3) {np.mean(Mm>3):.2f}")
    print("chain shape", ch.shape, "u0 med", np.median(ch[:,1]))
