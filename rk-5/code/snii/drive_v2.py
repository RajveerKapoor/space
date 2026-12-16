"""Driver v2 for S1/S1b: per epoch, run models until BOTH the published T_ph (S1) and the observed B-V
(S1b) are bracketed, or the model budget per epoch is spent.

Next T_inner from a secant in ln T_inner through the two models nearest the missing target, using the
measured local slopes of ln T_ph and B-V (driver v1 assumed T_ph proportional to T_inner, which is wrong here:
d ln T_ph / d ln T_inner = 0.2-0.5).  The choice of T_inner does not affect the evaluation; it only decides
which models exist.  Evaluation stays in killtest_eval.py.

usage: python drive_v2.py jobs.txt outdir [wait_pid] [max_models_per_epoch=5]
outdir 'auto': results/snii/models for cs_* tags, results/snii/models_em for em_* tags
jobs.txt lines: tag t_exp v_ph n Z T_target [T_inner_first]
"""
import glob
import os
import shutil
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theta_fit as tf                      # noqa: E402
from killtest_eval import EPOCHS, obs_mags  # noqa: E402

PY = "/tmp/claude-0/s/917648213917/scratchpad/mamba/tenv/bin/python"
RUN = "/home/user/space/rk-5/code/snii/iip_model.py"
RES = "/home/user/space/rk-5/results/snii"
LIVE = "/tmp/claude-0/s/917648213917/scratchpad/live_logs"
MARGIN_T = 0.02      # aim 2% beyond the T_ph target
MARGIN_C = 0.05      # aim 0.05 mag beyond the colour target


def load(tag, outdir, e):
    rows = []
    for f in glob.glob(os.path.join(outdir, f"{tag}_*.npz")):
        d = np.load(f)
        if not np.isfinite(d["T_ph"]):
            continue
        mm = tf.model_surface_mags(d["lam"], d["Llam"], float(d["v_ph"]), float(d["t_exp"]), z=e["z"], ebv=e["ebv"])
        rows.append(dict(x=np.log(float(d["T_inner"])), lT=np.log(float(d["T_ph"])), bv=mm["B"] - mm["V"]))
    return sorted(rows, key=lambda r: r["x"])


def run(tag, t, v, n, Z, Tin, outdir):
    out = os.path.join(outdir, f"{tag}_{int(round(Tin))}.npz")
    if os.path.exists(out):
        return
    # write the live log outside the repository, copy it in when the model ends (keeps the work tree clean while running)
    live = os.path.join(LIVE, os.path.basename(out).replace(".npz", ".log"))
    os.makedirs(LIVE, exist_ok=True)
    with open(live, "w") as lf:
        subprocess.run([PY, RUN, str(t), str(v), str(n), str(Z), str(Tin), out], stdout=lf, stderr=subprocess.STDOUT)
    shutil.copy(live, out.replace(".npz", ".log"))


def secant(rows, key, target):
    """ln T_inner where `key` reaches `target`, by a secant through the two models nearest the target."""
    rs = sorted(rows, key=lambda r: abs(r[key] - target))[:2]
    (x1, y1), (x2, y2) = (rs[0]["x"], rs[0][key]), (rs[1]["x"], rs[1][key])
    if abs(y2 - y1) < 1e-9:
        return None
    return x1 + (target - y1) * (x2 - x1) / (y2 - y1)


def main():
    jobs, outdir = sys.argv[1], sys.argv[2]
    if len(sys.argv) > 3 and int(sys.argv[3]) > 0:
        pid = int(sys.argv[3])
        while os.path.exists(f"/proc/{pid}"):
            time.sleep(20)
    nmax = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    for line in open(jobs):
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split()
        tag, t, v, n, Z, Tt = p[0], *map(float, p[1:6])
        e = EPOCHS[tag]
        if sys.argv[2] == "auto":
            outdir = os.path.join(RES, "models" if tag.startswith("cs") else "models_em")
        mo, _ = obs_mags(e)
        bv_obs = mo["B"] - mo["V"]
        rows = load(tag, outdir, e)
        if not rows:
            run(tag, t, v, n, Z, round(float(p[6]) if len(p) > 6 else 12000.0), outdir)
            rows = load(tag, outdir, e)
        while len(rows) < nmax:
            if not rows:
                print(tag, "no usable model", flush=True)
                break
            lT = np.array([r["lT"] for r in rows]); bv = np.array([r["bv"] for r in rows])
            needT = not (lT.min() <= np.log(Tt) <= lT.max())
            needC = not (bv.min() <= bv_obs <= bv.max())
            print(f"{tag}: N={len(rows)} T_ph={np.exp(lT).round()} B-V={bv.round(3)} target T={Tt} B-V={bv_obs:.3f}"
                  f" needT={needT} needC={needC}", flush=True)
            if not (needT or needC):
                print(tag, "bracketed (T_ph and colour)", flush=True)
                break
            cands = []
            if len(rows) == 1:
                # one model: slope-informed step (measured: dlnT_ph/dlnT_in ~ 0.4, d(B-V)/dlnT_in ~ -1.2), 30% overshoot,
                # clamped to 4-25% in T_inner; the T_ph target first if both are missing
                if needT:
                    dx = (np.log(Tt) - lT[0]) / 0.4 * 1.3
                else:
                    dx = (bv[0] - bv_obs) / 1.2 * 1.3
                dx = float(np.sign(dx) * np.clip(abs(dx), np.log(1.04), np.log(1.25)))
                cands.append(rows[0]["x"] + dx)
            else:
                if needT:
                    tt = np.log(Tt) + (np.log(1 + MARGIN_T) if lT.max() < np.log(Tt) else -np.log(1 + MARGIN_T))
                    cands.append(secant(rows, "lT", tt))
                if needC:
                    tc = bv_obs + (-MARGIN_C if bv.min() > bv_obs else MARGIN_C)
                    cands.append(secant(rows, "bv", tc))
            cands = [c for c in cands if c is not None and np.isfinite(c)]
            if not cands:
                print(tag, "secant failed", flush=True)
                break
            # cover the farther target; clamp the step to x0.6-x1.6 of the nearest model's T_inner
            xs = np.array([r["x"] for r in rows])
            far = max(cands, key=lambda c: np.min(np.abs(xs - c)))
            near = xs[np.argmin(np.abs(xs - far))]
            xnew = float(np.clip(far, near + np.log(0.6), near + np.log(1.6)))
            Tin = round(float(np.exp(xnew)) / 10) * 10
            if any(abs(np.exp(r["x"]) - Tin) < 50 for r in rows):
                print(tag, "would repeat a model; stop", flush=True)
                break
            print(f"{tag}: next T_inner = {Tin}", flush=True)
            run(tag, t, v, n, Z, Tin, outdir)
            rows = load(tag, outdir, e)
        # ---- refinement phase (PLAN.md S1 interpolation-accuracy rule, 2026-12-16 08:05 UTC) ----
        while len(rows) < max(nmax, 6) and rows:
            pts = []
            for key, tgt, lim in (("lT", np.log(Tt), np.log(1.08)), ("bv", bv_obs, 0.15)):
                xs_ = [r["x"] for r in rows]; ys_ = [r[key] for r in rows]
                for k in range(len(rows) - 1):
                    a, b_ = ys_[k], ys_[k + 1]
                    if (a - tgt) * (b_ - tgt) <= 0 and a != b_:
                        if abs(b_ - a) > lim:
                            pts.append(xs_[k] + (tgt - a) / (b_ - a) * (xs_[k + 1] - xs_[k]))
                        break
            if not pts:
                print(tag, "refined: all target brackets within tolerance", flush=True)
                break
            if len(pts) == 2 and abs(pts[0] - pts[1]) < np.log(1.03):
                pts = [0.5 * (pts[0] + pts[1])]
            Tin = round(float(np.exp(pts[0])) / 10) * 10
            if any(abs(np.exp(r["x"]) - Tin) / Tin < 0.01 for r in rows):
                Tin = round(float(np.exp(pts[-1])) / 10) * 10
                if any(abs(np.exp(r["x"]) - Tin) / Tin < 0.01 for r in rows):
                    print(tag, "refinement point already modelled; stop", flush=True)
                    break
            print(f"{tag}: refine, next T_inner = {Tin}", flush=True)
            run(tag, t, v, n, Z, Tin, outdir)
            rows = load(tag, outdir, e)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
