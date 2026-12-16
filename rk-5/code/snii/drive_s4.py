"""S4 driver: tailored-EPM distance to SN 1987A (PLAN.md, S4, pre-registered commit 243036d).

Per primary epoch: iterate v* until the model's H-beta absorption-minimum velocity matches the observed one
(<= 3%, at most 3 models), moving T_inner towards the observed B-V at the same time; then bracket B-V at the final
v* and refine under the S1 rule (B-V bracket <= 0.15 mag), at most 6 models per epoch.
Distance per model: D = R_ph / Theta, with R_ph = v_ph,model * t and Theta from the BVI least-squares fit of the
(reddened) model surface magnitudes to the observed magnitudes. The epoch distance is interpolated in B-V between
the bracketing models at the final v*.

Usage: drive_s4.py run  <epoch_tag> [wait_pid]     # run/continue the model sequence for one epoch
       drive_s4.py eval                              # evaluate all epochs, write results/snii/s4_sn1987a.json
"""
import sys, os, glob, json, time, shutil, subprocess
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theta_fit as tf  # noqa: E402
from linevel import vmin  # noqa: E402

PY = "/tmp/claude-0/s/917648213917/scratchpad/mamba/tenv/bin/python"
RUN = "/home/user/space/rk-5/code/snii/conv_diag.py"   # S1-prime settings: <=30 checks, stop when converged
RUN_ARGS = ["5e5", "31", "2e6", "1", "2"]               # packets, iterations, last packets, stop_if_converged, nthreads
RES = "/home/user/space/rk-5/results/snii"
MDIR = f"{RES}/models_87a"
LIVE = "/tmp/claude-0/s/917648213917/scratchpad/live_logs"
OSC87 = "/tmp/claude-0/s/917648213917/scratchpad/osc87/SN1987A.json"
T0 = 46849.816
EBV, RV, Z, N = 0.17, 3.1, 0.5, 10.0
KPC_KM = 3.0856775814913673e16
D_REF, D_REF_ERR = 49.59, float(np.hypot(0.55, 0.7))

# Menzies+87 (SAAO; OSC source 47) BVI at the pre-registered epochs
EPOCHS = {
    "a87_e1": dict(t=2.0540, B=4.75, V=4.52, I=4.12, primary=True),
    "a87_e2": dict(t=3.0440, B=4.81, V=4.45, I=4.00, primary=True),
    "a87_e3": dict(t=4.1140, B=4.95, V=4.43, I=3.95, primary=True),
    "a87_e4": dict(t=5.0440, B=5.10, V=4.45, I=3.91, primary=False),
}
TIN0 = {"a87_e1": 13000.0, "a87_e2": 11500.0, "a87_e3": 10500.0, "a87_e4": 10000.0}


def obs_hbeta():
    """Observed H-beta absorption-minimum velocities (spectral date + 0.2 d) and the power-law fit."""
    d = json.load(open(OSC87))["SN1987A"]
    pts = []
    for s in d["spectra"]:
        t = float(s["time"]) - T0 + 0.2
        if not (1.0 < t < 8.0):
            continue
        a = np.array([[float(x[0]), float(x[1])] for x in s["data"]])
        pts.append((t, vmin(a[:, 0], a[:, 1], "Hb", v_hi=22000)))
    pts = np.array(sorted(pts))
    b, la = np.polyfit(np.log(pts[:, 0]), np.log(pts[:, 1]), 1)
    return pts, (np.exp(la), b)


def v_obs(t):
    _, (a, b) = obs_hbeta()
    return a * t ** b


def model_rows(tag):
    e = EPOCHS[tag]
    rows = []
    for f in sorted(glob.glob(f"{MDIR}/{tag}_*.npz")):
        d = np.load(f)
        if not np.isfinite(d["T_ph"]) or not bool(d["converged"]):
            continue          # S1-prime validity rule: only TARDIS-converged models count
        mm = tf.model_surface_mags(d["lam"], d["Llam"], float(d["v_ph"]), float(d["t_exp"]), ebv=EBV, Rv=RV)
        th, thb = tf.theta_from_mags(mm, {b: e[b] for b in "BVI"})
        R = float(d["v_ph"]) * float(d["t_exp"]) * 86400.0          # km
        D = R / th / KPC_KM                                              # kpc
        rows.append(dict(file=os.path.basename(f), v_star=float(d["v_star"]), T_inner=float(d["T_inner"]),
                         T_ph=float(d["T_ph"]), v_ph=float(d["v_ph"]), v_hb=vmin(d["lam"], d["Llam"], "Hb", v_hi=22000),
                         BV=mm["B"] - mm["V"], VI=mm["V"] - mm["I"], D=D,
                         D_band={b: R / thb[b] / KPC_KM for b in "BVI"}, converged=bool(d["converged"])))
    return rows


def next_model(tag):
    """Return (v_star, T_inner) of the next model, or None if the epoch is final / budget exhausted."""
    e = EPOCHS[tag]
    bv_obs = e["B"] - e["V"]; vo = v_obs(e["t"])
    rows = model_rows(tag)
    if not rows:
        return round(vo / 1.06), TIN0[tag]
    if len(rows) >= 6:
        return None
    last = rows[-1] if len(rows) == 1 else max(rows, key=lambda r: os.path.getmtime(f"{MDIR}/{r['file']}"))
    # stage 1: velocity match on the most recent model
    vratio = vo / last["v_hb"]
    nvel = len({round(r["v_star"]) for r in rows})
    if abs(vratio - 1) > 0.03:
        if nvel >= 3:
            return None                                                   # INFEASIBLE (pre-registered)
        dT = np.exp(np.clip((last["BV"] - bv_obs) / 1.2, np.log(1 / 1.15), np.log(1.15)))
        return round(last["v_star"] * vratio), round(last["T_inner"] * dT)
    # stage 2: bracket and refine B-V at this v*
    vs = last["v_star"]
    same = sorted([r for r in rows if abs(r["v_star"] / vs - 1) < 0.005], key=lambda r: r["T_inner"])
    bvs = np.array([r["BV"] for r in same]); lt = np.log([r["T_inner"] for r in same])
    lo = [r for r in same if r["BV"] >= bv_obs]; hi = [r for r in same if r["BV"] < bv_obs]
    if lo and hi:
        a = max(lo, key=lambda r: r["T_inner"]); b = min(hi, key=lambda r: r["T_inner"])
        if abs(a["BV"] - b["BV"]) <= 0.15:
            return None                                                   # final
        x = np.log(a["T_inner"]) + (bv_obs - a["BV"]) / (b["BV"] - a["BV"]) * (np.log(b["T_inner"]) - np.log(a["T_inner"]))
        return round(vs), round(np.exp(x))
    # not bracketed: step past the observed colour, slope-informed (about -1.2 mag per unit ln T_inner), 4-25%
    r0 = same[-1] if hi == [] else same[0]
    dx = (r0["BV"] - bv_obs) / 1.2 * 1.3
    dx = np.sign(dx) * np.clip(abs(dx), np.log(1.04), np.log(1.25))
    return round(vs), round(r0["T_inner"] * np.exp(dx))


def run(tag, wait_pid=0):
    os.makedirs(MDIR, exist_ok=True); os.makedirs(LIVE, exist_ok=True)
    while wait_pid and os.path.exists(f"/proc/{wait_pid}"):
        time.sleep(30)
    e = EPOCHS[tag]
    while True:
        nm = next_model(tag)
        if nm is None:
            print(f"{tag}: final (or budget exhausted); {len(model_rows(tag))} models", flush=True)
            return
        vs, Tin = nm
        out = f"{MDIR}/{tag}_{int(vs)}_{int(Tin)}.npz"
        if os.path.exists(out):
            print(f"{tag}: repeat {out}; stopping", flush=True)
            return
        print(f"{tag}: next v*={vs} T_inner={Tin} (v_obs={v_obs(e['t']):.0f})", flush=True)
        live = f"{LIVE}/{os.path.basename(out).replace('.npz', '.log')}"
        with open(live, "w") as lf:
            subprocess.run([PY, RUN, str(e["t"]), str(vs), str(N), str(Z), str(Tin), out, *RUN_ARGS], stdout=lf, stderr=subprocess.STDOUT)
        shutil.copy(live, out.replace(".npz", ".log"))


def evaluate():
    pts, (a, b) = obs_hbeta()
    res = dict(hbeta_obs=[[float(x), float(y)] for x, y in pts], hbeta_fit=dict(a=float(a), b=float(b)), epochs={})
    Ds = []
    for tag, e in EPOCHS.items():
        rows = model_rows(tag)
        if not rows:
            continue
        bv_obs = e["B"] - e["V"]; vo = v_obs(e["t"])
        last_v = max(rows, key=lambda r: os.path.getmtime(f"{MDIR}/{r['file']}"))["v_star"]
        same = sorted([r for r in rows if abs(r["v_star"] / last_v - 1) < 0.005], key=lambda r: r["T_inner"])
        D = None; extrap = None
        if len(same) >= 2:
            bvs = np.array([r["BV"] for r in same]); lD = np.log([r["D"] for r in same])
            o = np.argsort(bvs)
            D = float(np.exp(np.interp(bv_obs, bvs[o], lD[o])))
            extrap = float(max(0.0, bvs.min() - bv_obs, bv_obs - bvs.max()))
        res["epochs"][tag] = dict(t=e["t"], primary=e["primary"], v_hb_obs=float(vo), BV_obs=bv_obs, D_kpc=D,
                                  colour_extrapolation=extrap, models=rows)
        if e["primary"] and D is not None:
            Ds.append(D)
    if len(Ds) == 3:
        Dm = float(np.mean(Ds)); sd = float(max(np.std(Ds, ddof=1) / np.sqrt(3), 0.10 / np.sqrt(3) * Dm))
        Q = Dm / D_REF; sQ = Q * float(np.hypot(sd / Dm, D_REF_ERR / D_REF))
        verdict = ("CONSISTENT" if abs(Q - 1) <= 2 * sQ else ("EPM SHORT" if Q < 1 else "EPM LONG"))
        res.update(D_87A=Dm, sigma_D=sd, Q=Q, sigma_Q=sQ, verdict=verdict, validated_5pct=bool(abs(Q - 1) <= 0.05 and verdict == "CONSISTENT"))
    json.dump(res, open(f"{RES}/s4_sn1987a.json", "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in res.items() if k != "epochs"}, indent=1, default=float))
    for tag, r in res["epochs"].items():
        print(tag, "D=", r["D_kpc"], "extrap=", r["colour_extrapolation"],
              [(m["v_star"], m["T_inner"], round(m["T_ph"]), round(m["v_hb"]), round(m["BV"], 3), round(m["D"], 2)) for m in r["models"]])


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    else:
        evaluate()
