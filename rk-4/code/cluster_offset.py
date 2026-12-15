"""Bright-star (Cepheid, G=6-11) minus faint-star (cluster members, G~15-17) DR4 parallax offset."""
import numpy as np, pandas as pd
from cluster_dr4 import tap, D

cc = pd.read_csv(D + "cluster_cepheids_dr4.csv", dtype={"dr4_id": str, "dr3_id": str})
cl = pd.read_csv(D + "clusters_dr4.csv")
cc["plx_use"], cc["eplx_use"], cc["src"] = cc.plx, cc.eplx, cc.origin
i = cc.cepheid == "X-VUL"  # acceleration (jerk) solution: parallax from nss_acceleration_astro
acc = tap(f"SELECT parallax, parallax_error FROM gaiadr4.nss_acceleration_astro WHERE source_id={cc.loc[i, 'dr4_id'].iloc[0]}")
cc.loc[i, ["plx_use", "eplx_use", "src"]] = [acc.parallax.iloc[0], acc.parallax_error.iloc[0], "nss_acceleration_astro"]
cc["p"] = cc.plx_use - cc.zpb
m = cc.merge(cl[["cepheid", "cluster", "plx4", "e_stat4", "plx22", "e_tot22", "N4", "redchi4", "sample", "medG"]], on="cepheid")
m["D"] = (m.p - m.plx4) * 1e3
m["eD"] = np.sqrt((1.1 * m.eplx_use) ** 2 + m.e_stat4 ** 2) * 1e3
pd.set_option("display.width", 220)
print(m[["cepheid", "cluster", "g", "src", "gof", "p", "plx4", "D", "eD", "sample"]].round(4).to_string())


def wmean(s):
    w = 1 / s.eD ** 2
    mu = np.sum(w * s.D) / np.sum(w)
    e = 1 / np.sqrt(np.sum(w))
    chi = np.sum(w * (s.D - mu) ** 2)
    return mu, e, chi, len(s)


if __name__ == "__main__":
    for lab, s in [("all", m), ("single-star sol.", m[~m.src.str.contains("nss")]),
                   ("single, gof<5", m[(m.gof < 5) & ~m.src.str.contains("nss")]),
                   ("Gold sample", m[m["sample"] == "Gold"]), ("G>8", m[m.g > 8]), ("G<8", m[m.g < 8])]:
        mu, e, chi, n = wmean(s)
        print(f"{lab:18s} N={n:2d} <Cep-cluster> = {mu:+.1f} ± {e:.1f} µas  chi2={chi:.1f}/{n-1}  "
              f"scaled err {e*np.sqrt(max(1, chi/(n-1))):.1f}  median {np.median(s.D):+.1f}")
    m.to_csv(D + "cluster_vs_cepheid_dr4.csv", index=False)
