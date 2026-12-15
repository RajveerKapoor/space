"""Where does the NGC 5584 / SN 2007af anomaly sit: in the distance or in the supernova?

mu_SN = mu_Ceph + delta, with delta = +0.337 +- 0.093 from the mean-shift test (host_mismatch.py).  The SN-only part of
the error is sqrt(0.093^2 - 0.053^2) (the Cepheid distance error 0.053 is inside delta's error).
Compare mu_SN with the non-Cepheid distances in results/n5584_distances.csv.
"""
import numpy as np, pandas as pd
d = pd.read_csv("/home/user/space/rk-4/results/n5584_distances.csv")
mu_ceph, e_ceph, delta, e_delta = 31.772, 0.053, 0.337, 0.093
mu_sn, e_sn = mu_ceph + delta, np.sqrt(e_delta ** 2 - e_ceph ** 2)
rows = []
for _, r in d.iterrows():
    if r.method.startswith("SN 2007af") or r.method.startswith("JWST Cepheids"):
        continue
    D = mu_sn - r.mu; e = np.hypot(e_sn, r.err)
    rows.append(dict(method=r.method, mu=r.mu, err=r.err, SN_minus_indicator=D, err_diff=e, z=D / e,
                     distance_shortfall_vs_SN_sigma=(mu_sn - r.mu) / r.err))
out = pd.DataFrame(rows)
print(f"mu_SN = {mu_sn:.3f} +- {e_sn:.3f}")
print(out.round(3).to_string())
out.to_csv("/home/user/space/rk-4/results/n5584_resolve.csv", index=False)
