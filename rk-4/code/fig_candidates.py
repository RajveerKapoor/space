"""Rotation (direction) test for the published black-hole candidates and controls.

For each event: z(phi) = theta_E/sigma for the photometric trajectory rotated by phi on the sky (points), and the
curve expected for a pure lensing signal at phi = 0, z(0) C(phi) (line). A real deflection follows the line.

usage: python fig_candidates.py out.pdf
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import common as C
import event_audit as E
import ulens as U

plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.linewidth": 0.6, "xtick.direction": "in",
                     "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
INK, ACC, GREY = "#1f2a44", "#c0392b", "#8a8f98"
# (label, source_id, results dir, branch)
EVENTS = [("Izanamisia", 4511290951726598656, "candidates_cal", None),
          ("Anubysia", 5254312773454650880, "candidates_cal", None),
          ("Asphodelysia", 4056592213195572736, "candidates_cal", None),
          ("Velysia", 4055680099471023616, "candidates_cal", None),
          ("Acherysia", 5968055622725412736, "candidates_cal", None),
          ("Nyxia", 5958235373313851904, "candidates_cal", None),
          ("Arawnisia", 1863548552693642496, "candidates_cal", None),
          ("Erebysia", 5864390372320262144, "candidates_cal", None),
          ("OB150142", 4042386316815947648, "candidates_cal", None)]


def rotation_curve(sid, P):
    ml = C.ml_table()
    a = U.load_astrometry(C.epoch_files()[sid])
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = P.get("t0par", ml.loc[sid].t0par)
    geo = U.Geometry(a["t"], ra, dec, t0par)
    p = P.get("pmap") or [P[k][1] for k in ("t0", "u0", "tE", "piEN", "piEE")]
    E.ERR_K = E.calib_k(a["g_mag"])
    fs = min(P["fsG_map"], 1.0)
    y = a["w"]
    e0 = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    tm, _ = E.lens_template(a, geo, p, fs)
    X0 = E.design(a)
    _, _, chi = E.wls(E.design(a, [tm]), y, e0)
    s = np.sqrt(max(1.0, chi / (len(y) - 6)))
    e = e0 * s * E.ERR_K
    W = 1 / e ** 2
    Q, _ = np.linalg.qr(X0 * np.sqrt(W)[:, None])

    def proj(v):
        vw = v * np.sqrt(W)
        return vw - Q @ (Q.T @ vw)

    phis = np.radians(np.arange(0, 360, 5))
    z, Cp = [], []
    T0 = proj(tm)
    for ph in phis:
        tmr, _ = E.lens_template(a, geo, p, fs, ph)
        c, cv, _ = E.wls(E.design(a, [tmr]), y, e)
        z.append(c[5] / np.sqrt(cv[5, 5]))
        Tp = proj(tmr)
        Cp.append(T0 @ Tp / np.sqrt((T0 @ T0) * (Tp @ Tp)))
    c, cv, _ = E.wls(E.design(a, [tm]), y, e)
    return np.degrees(phis), np.array(z), np.array(Cp), c[5], np.sqrt(cv[5, 5])


def main(out):
    n = len(EVENTS)
    ncol = 3
    fig, axs = plt.subplots(int(np.ceil(n / ncol)), ncol, figsize=(7.1, 2.0 * np.ceil(n / ncol)), sharex=True)
    for ax, (lab, sid, sub, br) in zip(axs.flat, EVENTS):
        s = json.load(open(os.path.join(R, sub, f"{sid}.json")))
        bp = s.get("branch_prob") or {}
        br = br or max((x for x in ("p", "m") if "error" not in s[x]), key=lambda x: bp.get(x, 0.5))
        P = s[br]["phot"]
        phi, z, Cp, th, eth = rotation_curve(sid, P)
        phi = (phi + 180) % 360 - 180
        o = np.argsort(phi)
        ax.axhline(0, color="0.75", lw=0.5)
        ax.axvline(0, color=ACC, lw=0.6, ls=":")
        ax.plot(phi[o], (z[0] * Cp)[o], "-", color=ACC, lw=1.0)
        ax.plot(phi[o], z[o], "o", ms=2.2, color=INK)
        ax.set_title(f"{lab} ($u_0{'>' if br == 'p' else '<'}0$): " + rf"$\theta_{{\rm E}}={th:.2f}\pm{eth:.2f}$",
                     fontsize=7.5)
        ax.set_xlim(-180, 180)
        ax.set_xticks([-180, -90, 0, 90, 180])
    for ax in axs[-1]:
        ax.set_xlabel(r"trajectory rotated by $\phi$ (deg)")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$\theta_{\rm E}/\sigma$")
    for ax in list(axs.flat)[n:]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(out)


if __name__ == "__main__":
    main(sys.argv[1])
