"""Per-host Cepheid-vs-SN mismatch: add one free offset delta_h to the calibrator-SN rows of host h
(mean-shift outlier model).  delta_h = mu_SN,h - mu_Ceph,h  (positive: the SN says farther / fainter M_B).
Also the effective SN weight of each host: sigma_eff = (1' C_hh^-1 1)^-1/2 of its light curves."""
import numpy as np, pandas as pd
from host_scatter import S, L, P, U, I46, hostmap

def shift_test(j):
    Lx = np.column_stack([L, U[:, j]])
    H = Lx.T @ P @ Lx
    Hi = np.linalg.inv(H)
    q = Hi @ (Lx.T @ (P @ S.y))
    return q[-1], np.sqrt(Hi[-1, -1]), 10 ** (q[I46] / 5)

rows = []
for j in range(37):
    d, e, h = shift_test(j)
    r = np.flatnonzero(U[:, j])
    Ch = S.C[np.ix_(r, r)]
    seff = 1 / np.sqrt(np.ones(len(r)) @ np.linalg.solve(Ch, np.ones(len(r))))
    rows.append(dict(idx=j, host=hostmap.host[j], sne=hostmap.sne[j], n_lc=len(r), n_ceph=int(np.sum(S.L[:3130, j] != 0)),
                     sig_eff_SN=seff, delta=d, e_delta=e, z=d / e, H0_if_freed=h))
df = pd.DataFrame(rows)
df.to_csv("/home/user/space/rk-4/results/host_mismatch.csv", index=False)
print(df.sort_values("z").round(3).to_string())
print("weighted mean delta %.4f; chi2 of deltas about 0 (not independent) %.1f" % (np.sum(df.delta / df.e_delta**2) / np.sum(1 / df.e_delta**2), np.sum(df.z**2)))
