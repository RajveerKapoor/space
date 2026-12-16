"""Sequential driver for the S1 kill test: two (or three) models per epoch bracketing the target T_ph.
usage: python drive_killtest.py jobs.txt outdir [wait_pid]
jobs.txt lines: tag t_exp v_ph n Z T_target [T_inner_first]
"""
import os, sys, time, subprocess, glob
import numpy as np
PY = "/tmp/claude-0/s/917648213917/scratchpad/mamba/tenv/bin/python"
RUN = "/home/user/space/rk-5/code/snii/iip_model.py"


def ratio_estimate(outdir):
    r = []
    for f in glob.glob(os.path.join(outdir, "*.npz")):
        d = np.load(f)
        if np.isfinite(d["T_ph"]):
            r.append(float(d["T_ph"]) / float(d["T_inner"]))
    return np.median(r) if r else 0.72


def run(tag, t, v, n, Z, Tin, outdir):
    out = os.path.join(outdir, f"{tag}_{int(round(Tin))}.npz")
    if os.path.exists(out):
        return np.load(out)
    with open(out.replace(".npz", ".log"), "w") as lf:
        subprocess.run([PY, RUN, str(t), str(v), str(n), str(Z), str(Tin), out], stdout=lf, stderr=subprocess.STDOUT)
    return np.load(out) if os.path.exists(out) else None


def main():
    jobs, outdir = sys.argv[1], sys.argv[2]
    if len(sys.argv) > 3:
        pid = int(sys.argv[3])
        while os.path.exists(f"/proc/{pid}"):
            time.sleep(20)
    for line in open(jobs):
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split()
        tag, t, v, n, Z, Tt = p[0], *map(float, p[1:6])
        have = [np.load(f) for f in glob.glob(os.path.join(outdir, f"{tag}_*.npz"))]
        if len(p) > 6 and not have:
            TinA = float(p[6])
        elif have:
            TinA = None
        else:
            TinA = Tt / ratio_estimate(outdir)
        if TinA is not None:
            d = run(tag, t, v, n, Z, round(TinA), outdir)
            have = [np.load(f) for f in glob.glob(os.path.join(outdir, f"{tag}_*.npz"))]
        for attempt in range(2):
            Tph = np.array([float(h["T_ph"]) for h in have if np.isfinite(h["T_ph"])])
            if len(Tph) == 0:
                print(tag, "no converged model", flush=True); break
            if (Tph.min() <= Tt <= Tph.max()):
                print(tag, "bracketed", sorted(Tph), flush=True); break
            # aim 3% beyond the target on the missing side, assuming T_ph proportional to T_inner locally
            h = have[int(np.argmin(np.abs(Tph - Tt)))]
            aim = Tt * (1.03 if Tph.max() < Tt else 0.97)
            TinB = float(h["T_inner"]) * aim / float(h["T_ph"])
            run(tag, t, v, n, Z, round(TinB), outdir)
            have = [np.load(f) for f in glob.glob(os.path.join(outdir, f"{tag}_*.npz"))]
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
