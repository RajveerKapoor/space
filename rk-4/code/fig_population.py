"""Population figures: (1) mirror test, (2) direction test.

usage: python fig_population.py poptest_table.csv outdir
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.6, "xtick.direction": "in",
                     "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
PHI = np.arange(0, 360, 10)
INK, ACC, GREY = "#1f2a44", "#c0392b", "#8a8f98"


def mirror(d, out):
    dd = d[~d.piE_zero.fillna(False).astype(bool)]
    zc = (dd.gaia_thetaE / dd.gaia_thetaE_err).replace([np.inf, -np.inf], np.nan).dropna().values
    z1 = (dd.thetaE / dd.thetaE_err).values
    bins = np.r_[-np.inf, np.arange(-20, 20.5, 1.0), np.inf]
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.7), sharey=True)
    for ax, z, title in ((axs[0], zc, "Gaia DR4 catalogue ($\\theta_{\\rm E}/\\sigma$ as published)"),
                         (axs[1], z1, "This work (same trajectory and branch)")):
        zc_ = np.clip(z, -20.5, 20.5)
        h, e = np.histogram(zc_, bins=np.arange(-21, 21.5, 1.0))
        x = 0.5 * (e[1:] + e[:-1])
        ax.bar(x, h, width=1.0, color=np.where(x < 0, ACC, INK), alpha=0.85, lw=0)
        # mirror of the negative side
        ax.step(-x[x < 0][::-1], h[x < 0][::-1], where="mid", color=ACC, lw=1.0, ls="--",
                label="negative side, mirrored")
        ax.set_yscale("log")
        ax.set_ylim(0.7, 400)
        ax.set_xlim(-21, 21)
        ax.set_xlabel(r"$z=\theta_{\rm E}/\sigma_{\theta_{\rm E}}$ (clipped at $\pm20$)")
        ax.set_title(title, fontsize=8.5)
        npos, nneg = (z > 5).sum(), (z < -5).sum()
        ax.text(0.03, 0.95, f"$z>5$: {npos}\n$z<-5$: {nneg}", transform=ax.transAxes, va="top", fontsize=8)
    axs[0].set_ylabel("events")
    axs[1].legend(fontsize=7, loc="upper right", frameon=False)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def direction(d, out):
    dd = d[~d.piE_zero.fillna(False).astype(bool)].copy()
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.7))
    ax = axs[0]
    phic = dd.phi_best.values
    zmax = dd.zmax_dirfree.values
    edges = np.arange(-185, 186, 10)
    for k, col, lab in ((3, GREY, r"$z_{\max}>3$"), (5, INK, r"$z_{\max}>5$"), (7, ACC, r"$z_{\max}>7$")):
        m = zmax > k
        h, _ = np.histogram(phic[m], edges)
        # -180 and 180 are the same bin
        h[0] += h[-1]
        h = h[:-1]
        ax.step(edges[:-2] + 5, h, where="mid", color=col, lw=1.2, label=f"{lab} ({m.sum()})")
        ax.axhline(m.sum() / 36, color=col, lw=0.6, ls=":")
    ax.set_xlabel(r"angle of strongest signal from trajectory, $\phi_{\rm best}$ (deg)")
    ax.set_ylabel("events per 10$^\\circ$")
    ax.set_xlim(-180, 180)
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.legend(fontsize=7, frameon=False)
    ax.text(0.02, 0.97, "dotted: isotropic\n(systematics)", transform=ax.transAxes, va="top", fontsize=7, color=GREY)
    # z_max against phi_best
    ax = axs[1]
    for c in (90, 180, 270):
        for lo in (c - 35, c - 35 - 360):
            ax.axvspan(lo, lo + 70, color="0.92", lw=0)
    ax.axvspan(-35, 35, color="#f6d5d1", lw=0)
    m = zmax > 2
    near = np.abs(phic) <= 30
    jit = np.random.default_rng(0).uniform(-3.5, 3.5, len(phic))
    ax.scatter(phic[m & ~near] + jit[m & ~near], zmax[m & ~near], s=6, color=GREY, lw=0)
    ax.scatter(phic[m & near] + jit[m & near], zmax[m & near], s=7, color=INK, lw=0)
    ax.set_yscale("log")
    ax.set_xlim(-180, 180)
    ax.set_ylim(2, 15)
    ax.set_yticks([2, 3, 5, 7, 10, 15])
    ax.set_yticklabels(["2", "3", "5", "7", "10", "15"])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_xlabel(r"$\phi_{\rm best}$ (deg)")
    ax.set_ylabel(r"$z_{\max}$ (best of both $u_0$ branches)")
    ax.text(0, 13.5, "signal\nwindow", ha="center", va="top", fontsize=7, color=ACC)
    ax.text(90, 13.5, "control", ha="center", va="top", fontsize=7, color=GREY)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


if __name__ == "__main__":
    d = pd.read_csv(sys.argv[1])
    os.makedirs(sys.argv[2], exist_ok=True)
    mirror(d, os.path.join(sys.argv[2], "fig_mirror.pdf"))
    direction(d, os.path.join(sys.argv[2], "fig_direction.pdf"))
