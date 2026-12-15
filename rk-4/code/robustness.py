"""Finite-sample robustness of the SH0ES H0: how much data must be removed to remove the tension?

Removing a set S of rows from a GLS fit equals adding one free nuisance parameter per removed row.  With
P = C^-1, H = L'PL, b = L'Py, the fit without S is
    H_eff = H - (PL)_S' P_SS^-1 (PL)_S ,   b_eff = b - (PL)_S' P_SS^-1 (Py)_S ,   q = H_eff^-1 b_eff
(parameters left without data, e.g. a removed host's distance, are dropped).  This is exact and cheap,
so greedy deletion with exact refits is feasible.  Greedy deletion gives an upper bound on the minimum
number of units that must go; it is the adversarial (worst-case) direction: at each step remove the unit
whose removal lowers H0 most.
Units: SN-host galaxies (Cepheids + SN of a host), calibrator SN light curves, Hubble-flow SNe, Cepheids,
anchors.  Targets: H0 <= 67.4 (Planck 2018 LCDM) and tension with 67.4 +- 0.5 below 3 sigma / 2 sigma.
"""
import json, sys
import numpy as np, pandas as pd
from shoes import ShoesSystem, ROWS

S = ShoesSystem()
P = S.Ci
PL = P @ S.L
Py = P @ S.y
H = S.L.T @ PL
b = S.L.T @ Py
NP = S.L.shape[1]
PLANCK, EPL = 67.4, 0.5


def solve_without(rows, drop_params=()):
    keep = np.setdiff1d(np.arange(NP), np.array(drop_params, int))
    if len(rows):
        rows = np.asarray(rows)
        Pss = P[np.ix_(rows, rows)]
        A = PL[rows]
        X = np.linalg.solve(Pss, np.column_stack([A, Py[rows]]))
        He = H - A.T @ X[:, :NP]
        be = b - A.T @ X[:, NP]
    else:
        He, be = H, b
    He, be = He[np.ix_(keep, keep)], be[keep]
    Hi = np.linalg.inv(He)
    q = Hi @ be
    i46 = int(np.flatnonzero(keep == 46)[0])
    h = 10 ** (q[i46] / 5)
    return h, h * np.log(10) / 5 * np.sqrt(Hi[i46, i46])


def tension(h, e):
    return (h - PLANCK) / np.hypot(e, EPL)


def units():
    U = {}
    L = S.L
    for j in range(37):  # SN host galaxies: their Cepheids and their calibrator SNe
        r = np.flatnonzero(L[:, j] != 0)
        U[f"host{j:02d}"] = dict(rows=r, drop=[j], kind="host")
    a, z = ROWS["sn_calib"]
    for i in range(a, z):
        U[f"calSN{i}"] = dict(rows=[i], drop=[], kind="calib_SN_lc")
    a, z = ROWS["sn_flow"]
    for i in range(a, z):
        U[f"flowSN{i}"] = dict(rows=[i], drop=[], kind="flow_SN")
    return U


def greedy(cands, label, max_steps=60, stop_tension=None):
    removed_rows, removed_params, path = [], [], []
    h0, e0 = solve_without([])
    path.append(dict(step=0, removed=None, H0=h0, eH0=e0, tension=tension(h0, e0)))
    avail = dict(cands)
    for step in range(1, max_steps + 1):
        best = None
        for k, u in avail.items():
            h, e = solve_without(np.concatenate([removed_rows, u["rows"]]).astype(int), removed_params + list(u["drop"]))
            if best is None or h < best[1]:
                best = (k, h, e)
        k, h, e = best
        removed_rows = list(np.concatenate([removed_rows, avail[k]["rows"]]).astype(int))
        removed_params = removed_params + list(avail[k]["drop"])
        del avail[k]
        path.append(dict(step=step, removed=k, H0=h, eH0=e, tension=tension(h, e)))
        print(f"[{label}] step {step:2d} remove {k:12s} H0={h:.3f}±{e:.3f} tension={tension(h, e):.2f}σ", flush=True)
        if h <= PLANCK or (stop_tension is not None and tension(h, e) < stop_tension):
            break
    return pd.DataFrame(path)


if __name__ == "__main__":
    U = units()
    h0, e0 = solve_without([])
    print(f"baseline H0={h0:.3f}±{e0:.3f}, tension {tension(h0, e0):.2f}σ")
    which = sys.argv[1] if len(sys.argv) > 1 else "hosts"
    if which == "hosts":
        out = greedy({k: u for k, u in U.items() if u["kind"] == "host"}, "hosts", max_steps=37)
    elif which == "calsn":
        out = greedy({k: u for k, u in U.items() if u["kind"] == "calib_SN_lc"}, "calSN", max_steps=77)
    elif which == "flow":
        out = greedy({k: u for k, u in U.items() if u["kind"] == "flow_SN"}, "flowSN", max_steps=150)
    out.to_csv(f"/home/user/space/rk-4/results/greedy_deletion_{which}.csv", index=False)
