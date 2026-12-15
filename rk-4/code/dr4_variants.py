"""Gaia DR4 recalibration of the MW Cepheid zero point: all variants, and their H0 in the SH0ES R22 system."""
import sys
import numpy as np, pandas as pd
from scipy.optimize import minimize
from mwcal import load, fit, fmt
from shoes import ShoesSystem

D = "/home/user/space/rk-4/data/cepheids/"
df = load(); df["p4"] = df.plx4 - df.zp4; df["p4asa"] = df.plx_asa - df.zp_asa
base = df[df.flag.isna() & df.p4.notna()]
cl = pd.read_csv(D + "clusters_dr4.csv")
cc = pd.read_csv(D + "cluster_vs_cepheid_dr4.csv")
S = ShoesSystem()
REF = fit(base, base.plx_EDR3, base.e_plx_EDR3)["M1"]  # our EDR3 pipeline, R21 settings (zp prior 10 µas)
R22_ROW = -5.9034
rows = []


def add(label, o, note=""):
    dM = o["M1"] - REF
    H0, eH0 = S.h0_with_mw(R22_ROW + dM)
    Hmw, eHmw = S.h0_with_mw(R22_ROW + dM, only_mw=True)
    rows.append(dict(variant=label, M1=o["M1"], eM1=o["eM1"], zp=o.get("zp", np.nan), ezp=o.get("ezp", np.nan),
                     chi2=o["chi2"], dof=o["dof"], N=o["N"], dM_vs_EDR3=dM, H0_3anchor=H0, H0_MWonly=Hmw, note=note))
    print(f"{label:55s} {fmt(o)}  dM={dM:+.4f}  H0={H0:.2f} (MW-only {Hmw:.2f})", flush=True)


if __name__ == "__main__":
    add("EDR3 reference (R21 method, zp prior 10)", fit(base, base.plx_EDR3, base.e_plx_EDR3))
    add("EDR3, zp fixed 0", fit(base, base.plx_EDR3, base.e_plx_EDR3, zp_fixed=0))
    k = 1.1
    add("DR4 field, zp prior 10 (R21-like)", fit(base, base.p4, base.eplx4, k=k))
    add("DR4 field, zp free", fit(base, base.p4, base.eplx4, k=k, zp_prior=None))
    add("DR4 field, zp fixed 0 (trust tentative bias)", fit(base, base.p4, base.eplx4, k=k, zp_fixed=0))
    zc, ezc = -cc.D.pipe(lambda d: np.sum(d / cc.eD ** 2) / np.sum(1 / cc.eD ** 2)) / 1e3, 3.4e-3
    # zp prior centred on the cluster bright-faint test: fit convention zp = pi_true - pi_obs = -(Cep - cluster)
    o = fit(base.assign(_dummy=0), base.p4 + zc, base.eplx4, k=k, zp_prior=ezc)
    o["zp"] = o["zp"] + zc * 1e3
    add(f"DR4 field, zp prior from clusters ({zc*1e3:+.1f}±3.4)", o)
    g5 = base[base.gof4 < 5]
    add("DR4 field, gof<5, zp free", fit(g5, g5.p4, g5.eplx4, k=k, zp_prior=None))
    add("DR4 field, gof<5, zp fixed 0", fit(g5, g5.p4, g5.eplx4, k=k, zp_fixed=0))
    ss = base[base.origin4 == "all_source_astrometry"]
    add("DR4 field, single-star only, zp free", fit(ss, ss.p4, ss.eplx4, k=k, zp_prior=None))
    add("DR4 field, ASA single-star sols, zp free", fit(base, base.p4asa, base.eplx_asa, k=k, zp_prior=None))
    add("DR4 field, errors x1.3, zp free", fit(base, base.p4, base.eplx4, k=1.3, zp_prior=None))
    add("DR4 field, sig_int 0.08, zp free", fit(base, base.p4, base.eplx4, k=k, zp_prior=None, sig_int=0.08))
    add("DR4 field, b,Z free, zp free", fit(base, base.p4, base.eplx4, k=k, zp_prior=None, free_bZ=True))
    add("DR4 field, b=-3.30 Z=-0.22 (R22), zp free", fit(base, base.p4, base.eplx4, k=k, zp_prior=None, b=-3.2985, Z=-0.2166))
    add("DR4 field, b=-3.30 Z=-0.22 (R22), zp fixed 0", fit(base, base.p4, base.eplx4, k=k, zp_fixed=0, b=-3.2985, Z=-0.2166))
    wS = df[(df.flag.isna() | (df.flag == "**")) & df.p4.notna()]
    add("DR4 field + S Vul, SV Vul, zp free", fit(wS, wS.p4, wS.eplx4, k=k, zp_prior=None))
    al = df[df.p4.notna() & (df.gof4 < 20)]
    add("DR4 all 74 with gof<20 (incl. EDR3-unreliable), zp free", fit(al, al.p4, al.eplx4, k=k, zp_prior=None))
    br, fa = base[base.g4 < 9], base[base.g4 >= 9]
    add("DR4 field G<9 only, zp fixed 0", fit(br, br.p4, br.eplx4, k=k, zp_fixed=0))
    add("DR4 field G>=9 only, zp fixed 0", fit(fa, fa.p4, fa.eplx4, k=k, zp_fixed=0))
    e5 = np.sqrt(cl.e_stat4 ** 2 + 0.005 ** 2)
    add("DR4 cluster Cepheids, zp fixed 0", fit(cl, cl.plx4, e5, zp_fixed=0))
    add("DR4 cluster Cepheids, zp free", fit(cl, cl.plx4, e5, zp_prior=None))
    add("EDR3 cluster Cepheids (R22b), zp fixed 0", fit(cl, cl.plx22, cl.e_tot22, zp_fixed=0))
    pd.DataFrame(rows).to_csv("/home/user/space/rk-4/results/mw_anchor_dr4_variants.csv", index=False)
