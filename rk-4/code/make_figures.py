"""Figures for rk-4 (static PNGs, light surface)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/home/user/space/rk-4/results/"; F = "/home/user/space/rk-4/figures/"
BLUE, ORANGE, AQUA, GRAY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#8c8c8c", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#eeeeee", "grid.linewidth": 0.8, "lines.linewidth": 2, "savefig.dpi": 200})


def fig_anchor():
    d = pd.read_csv(R + "mw_anchor_dr4_variants.csv")
    keep = [0, 1, 2, 3, 4, 5, 6, 8, 10, 11, 12, 13, 16, 17, 18, 21, 19, 20]
    d = d.iloc[keep].iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    for i, r in d.iterrows():
        dr4 = r.variant.startswith("DR4"); col = BLUE if dr4 else GRAY
        ax.errorbar(r.dM_vs_EDR3, i, xerr=r.eM1, fmt="o", ms=5, color=col, ecolor=col, elinewidth=1.5, capsize=0)
        ax.text(0.20, i, "H0 = %.2f" % r.H0_3anchor, va="center", fontsize=8, color=INK2)
    ax.axvline(0, color=INK2, lw=1, ls=(0, (3, 3)))
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d.variant, fontsize=7.5)
    ax.set_xlim(-0.10, 0.25); ax.grid(axis="y", visible=False)
    ax.set_xlabel("M1 shift vs EDR3 calibration (mag); +0.01 mag ≈ +0.15 in H0")
    fig.suptitle("Gaia DR4 recalibration of the Milky Way Cepheid anchor (grey: EDR3, blue: DR4)", x=0.01, ha="left", fontsize=9.5, color=INK)
    fig.tight_layout(); fig.savefig(F + "fig1_mw_anchor_dr4.png"); plt.close(fig)


def fig_influence():
    h = pd.read_csv(R + "host_influence.csv").sort_values("z").reset_index(drop=True)
    m = pd.read_csv(R + "host_scatter_mocks.csv")
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    lo = np.quantile(m.minz, 0.05)
    ax.axhspan(-2, 2, color="#f2f2f2", zorder=0)
    ax.axhline(lo, color=INK2, lw=1, ls=(0, (3, 3)))
    ax.text(36.5, lo + 0.08, "5% of null mocks have their most negative host below this line (37-host look-elsewhere included)", ha="right", va="bottom", fontsize=7.5, color=INK2)
    for i, r in h.iterrows():
        c = ORANGE if r.host == "N5584" else BLUE
        ax.plot(i, r.z, "o", ms=6, color=c, mec="white", mew=1)
    ax.annotate("NGC 5584 (SN 2007af)\n" r"$\Delta H_0=-0.68\pm0.17$, p=0.003", (0, h.z[0]), (2.0, -4.25), fontsize=8, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set_xticks(range(37)); ax.set_xticklabels(h.host, rotation=90, fontsize=6.5)
    ax.set_ylabel("influence z of deleting host"); ax.set_ylim(-4.6, 3.2)
    fig.suptitle("Which SN host galaxies drive H0? Exact leave-one-host-out influence, standardized under the R22 covariance", x=0.01, ha="left", fontsize=9, color=INK)
    fig.tight_layout(); fig.savefig(F + "fig2_host_influence.png"); plt.close(fig)


def fig_greedy():
    g = pd.read_csv(R + "greedy_deletion_hosts.csv")
    m = pd.read_csv(R + "host_deletion_mocks_s1.csv"); mk = m[m.kind == "mock"]
    K = 15; k = np.arange(K + 1)
    drops = mk[[f"k{i}" for i in k]].values
    h0 = g.H0.values[0]
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    ax.fill_between(k, h0 - np.quantile(drops, 0.025, axis=0), h0 - np.quantile(drops, 0.975, axis=0), color="#dfe9f7", lw=0, label="mock null, 95% band (60 mocks)")
    ax.plot(k, h0 - np.median(drops, axis=0), color=GRAY, lw=1.5, label="mock null, median")
    ax.plot(g.step, g.H0, "-o", color=BLUE, ms=4, label="real data (greedy, adversarial)")
    ax.axhspan(67.4 - 0.5, 67.4 + 0.5, color="#f2f2f2", zorder=0); ax.text(0.5, 67.4, "Planck 2018 (67.4 ± 0.5)", va="center", ha="left", fontsize=8, color=INK2)
    for s, lab in [(7, "<3σ"), (12, "<2σ"), (27, "= Planck")]:
        r = g[g.step == s].iloc[0]; ax.annotate(lab + f" after {s}", (s, r.H0), (s + 0.8, r.H0 + 0.9), fontsize=8, color=INK,
                                                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set_xlabel("number of SN host galaxies removed (most H0-lowering first)"); ax.set_ylabel("H0 (km/s/Mpc)")
    ax.set_xlim(-0.5, 27.5); ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("Finite-sample robustness of the SH0ES ladder to adversarial host deletion", x=0.01, ha="left", fontsize=9.5, color=INK)
    fig.tight_layout(); fig.savefig(F + "fig3_greedy_deletion.png"); plt.close(fig)


def fig_budget():
    t = pd.read_csv(R + "tension_budget.csv")
    lab = {"EDR3 (R22)": "EDR3 anchor (R22)", "DR4 field, zp pinned by cluster test": "DR4 anchor, zp from cluster test",
           "DR4 field, zp free (self-calibrated)": "DR4 anchor, zp self-calibrated", "DR4 cluster Cepheids, zp 0": "DR4 cluster Cepheids"}
    rows = []
    for _, r in t.iterrows():
        s = lab[r.anchor] + ("" if not r.N5584_SN_offset_free else " + 2007af offset free") + (" + host scatter" if r.s_host > 0 else "")
        rows.append((s, r.H0, r.eH0, "ladder"))
    ext = [("SH0ES R22 (published)", 73.04, 1.04, "ext"), ("Local Distance Network 2025", 73.50, 0.81, "ext"),
           ("CCHP TRGB 2024/25", 70.39, np.sqrt(1.22**2 + 1.33**2 + 0.70**2), "ext"), ("TDCOSMO 2026", 71.1, 2.35, "ext"),
           ("Inverse ladder, free H(z) (this work)", 67.56, 0.67, "inv"), ("Planck 2018", 67.36, 0.54, "cmb"),
           ("SPT+ACT+Planck 2025", 67.19, 0.38, "cmb"), ("P-ACT-LB + DESI DR2 2025", 68.43, 0.27, "cmb")]
    allr = rows + ext
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    y = np.arange(len(allr))[::-1]
    for yi, (s, h, e, kind) in zip(y, allr):
        col = {"ladder": BLUE, "ext": GRAY, "inv": AQUA, "cmb": ORANGE}[kind]
        ax.errorbar(h, yi, xerr=e, fmt="o", ms=5, color=col, ecolor=col, elinewidth=1.5)
    ax.axvspan(67.36 - 0.54, 67.36 + 0.54, color="#fdeee6", zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in allr], fontsize=7.5); ax.grid(axis="y", visible=False)
    ax.axhline(y[len(rows) - 1] - 0.5, color="#dddddd", lw=1)
    ax.set_xlabel("H0 (km/s/Mpc)")
    fig.suptitle("Tension budget, December 2026 (blue: SH0ES-ladder variants refit here)", x=0.01, ha="left", fontsize=9.5, color=INK)
    fig.tight_layout(); fig.savefig(F + "fig4_tension_budget.png"); plt.close(fig)


def fig_clusters():
    d = pd.read_csv("/home/user/space/rk-4/data/cepheids/cluster_vs_cepheid_dr4.csv")
    print(d.columns.tolist())
    return d


if __name__ == "__main__":
    fig_anchor(); fig_influence(); fig_greedy(); fig_budget(); fig_clusters()
