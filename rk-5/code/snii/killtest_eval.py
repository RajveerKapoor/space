"""S1 kill-test evaluation: Theta/v from my TARDIS-main models vs published tailored-EPM values.

For each epoch: models at several T_inner -> (T_ph, per-band log S). Interpolate log m_model(band) linearly in
log T_ph to the published T_ph; Theta from BVI vs observed (interpolated) photometry; Theta/v with the published v_ph.
usage: python killtest_eval.py
"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import theta_fit as tf

OSC = "/tmp/claude-0/s/917648213917/scratchpad/osc"
RES = "/home/user/space/rk-5/results/snii"

# tag: (t_obs [d since t0], t_exp_model, v_ph, n, T_ph, ThetaOverV_pub, E(B-V), z, photometry source)
EPOCHS = {
    # Csornyei+23 Table 5 (SN 2005cs; t0 = MJD 53548.73; E = 0.03; v_hel(M51) = 463 km/s)
    "cs_e1": dict(t=11.61, v=4816, T=7106, tov=1.590, ebv=0.03, z=463/2.998e5, sn="SN2005cs", t0=53548.73, phot="osc10"),
    "cs_e2": dict(t=14.21, v=4223, T=6279, tov=2.038, ebv=0.03, z=463/2.998e5, sn="SN2005cs", t0=53548.73, phot="osc10"),
    "cs_e3": dict(t=19.12, v=3694, T=5998, tov=2.450, ebv=0.03, z=463/2.998e5, sn="SN2005cs", t0=53548.73, phot="osc10"),
    # Vogl+20 (SN 1999em; t relative to JD 2451474.04; E = 0.1; BVI as tabulated by Vogl+20)
    "em_1": dict(t=17.9, v=7609, T=7755, tov=1.46, ebv=0.10, z=770/2.998e5, phot=dict(B=14.02, V=13.84, I=13.48)),
    "em_2": dict(t=22.9, v=6553, T=6726, tov=2.02, ebv=0.10, z=770/2.998e5, phot=dict(B=14.25, V=13.81, I=13.44)),
    "em_3": dict(t=27.9, v=5748, T=6334, tov=2.56, ebv=0.10, z=770/2.998e5, phot=dict(B=14.47, V=13.86, I=13.40)),
}


def obs_mags(e):
    if isinstance(e["phot"], dict):
        return dict(e["phot"]), {b: 0.03 for b in "BVI"}
    m, s = {}, {}
    for b in "BVI":
        m[b], s[b], _ = tf.interp_phot(f"{OSC}/{e['sn']}.json", e["sn"], e["t0"], e["t"], b, "10")
    return m, s


S1P = "s1p" in sys.argv[1:]          # S1-prime mode: converged models from results/snii/models_s1p only


def evaluate(tag, mdir):
    e = EPOCHS[tag]
    files = sorted(glob.glob(f"{mdir}/{tag}_*.npz"))
    rows = []
    for f in files:
        d = np.load(f)
        if not np.isfinite(d["T_ph"]):
            continue
        if S1P and not bool(d["converged"]):
            continue          # S1-prime validity rule (PLAN.md): only TARDIS-converged models count
        # surface magnitudes use the model's OWN photospheric radius (v_ph_model * t_exp_model)
        mm = tf.model_surface_mags(d["lam"], d["Llam"], float(d["v_ph"]), float(d["t_exp"]), z=e["z"], ebv=e["ebv"])
        rows.append((float(d["T_ph"]), float(d["v_ph"]), float(d["T_inner"]), mm, bool(d["converged"]), float(d["wall"])))
    if not rows:
        return None
    rows.sort(key=lambda r: r[0])
    mo, so = obs_mags(e)
    lT = np.log10([r[0] for r in rows])
    m_at = {}
    for b in "BVI":
        mb = np.array([r[3][b] for r in rows])
        if len(rows) == 1:
            m_at[b] = mb[0]
        else:   # linear in log T_ph (extrapolation flagged below)
            m_at[b] = np.interp(np.log10(e["T"]), lT, mb) if lT.min() <= np.log10(e["T"]) <= lT.max() else \
                      np.polyval(np.polyfit(lT, mb, 1), np.log10(e["T"]))
    th, thb = tf.theta_from_mags(m_at, mo)
    th8, tov = tf.theta_units(th, e["v"])
    vm = np.array([r[1] for r in rows])
    v_at = vm[0] if len(rows) == 1 else (np.interp(np.log10(e["T"]), lT, vm) if lT.min() <= np.log10(e["T"]) <= lT.max()
                                         else np.polyval(np.polyfit(lT, vm, 1), np.log10(e["T"])))
    bracket = len(rows) > 1 and lT.min() <= np.log10(e["T"]) <= lT.max()
    col_model = (m_at["B"] - m_at["V"], m_at["V"] - m_at["I"])
    col_obs = (mo["B"] - mo["V"], mo["V"] - mo["I"])
    # ---- S1b (pre-registered 06:53 UTC): choose log T_inner so that model (reddened) B-V = observed B-V ----
    rows_i = sorted(rows, key=lambda r: r[2])
    lTi = np.log10([r[2] for r in rows_i])
    bv = np.array([r[3]["B"] - r[3]["V"] for r in rows_i])
    s1b = None
    if len(rows_i) >= 2:
        # colour decreases with T_inner; solve bv(x) = obs on the piecewise-linear curve, else extrapolate the end segment
        tgt = col_obs[0]
        x = None
        for k in range(len(rows_i) - 1):
            a, b_ = bv[k], bv[k + 1]
            if (a - tgt) * (b_ - tgt) <= 0 and a != b_:
                x = lTi[k] + (tgt - a) / (b_ - a) * (lTi[k + 1] - lTi[k]); seg = k; break
        extrap = 0.0
        if x is None:
            seg = 0 if abs(bv[0] - tgt) < abs(bv[-1] - tgt) else len(rows_i) - 2
            a, b_ = bv[seg], bv[seg + 1]
            x = lTi[seg] + (tgt - a) / (b_ - a) * (lTi[seg + 1] - lTi[seg])
            extrap = float(min(abs(tgt - bv.min()), abs(tgt - bv.max())))
        w = (x - lTi[seg]) / (lTi[seg + 1] - lTi[seg])
        m_b = {b: (1 - w) * rows_i[seg][3][b] + w * rows_i[seg + 1][3][b] for b in "BVI"}
        Tph_b = 10 ** ((1 - w) * np.log10(rows_i[seg][0]) + w * np.log10(rows_i[seg + 1][0]))
        vph_b = (1 - w) * rows_i[seg][1] + w * rows_i[seg + 1][1]
        th_b, thb_b = tf.theta_from_mags(m_b, mo)
        tov_b = tf.theta_units(th_b, e["v"])[1]
        s1b = dict(T_inner=10 ** x, T_ph=Tph_b, v_ph_model=vph_b, tov=tov_b, r=tov_b / e["tov"],
                   r_consistent=tov_b / e["tov"] * e["v"] / vph_b,
                   r_band={b: tf.theta_units(thb_b[b], e["v"])[1] / e["tov"] for b in "BVI"},
                   colour_extrapolation_mag=extrap, incomplete=extrap > 0.10,
                   VI_model=m_b["V"] - m_b["I"], VI_obs=col_obs[1])
    return dict(s1b=s1b, v_ph_model_at_T=v_at, r_consistent=tov / e["tov"] * e["v"] / v_at, tag=tag, n_models=len(rows), bracketed=bracket, T_ph_models=[round(r[0]) for r in rows],
                v_ph_models=[round(r[1]) for r in rows], T_target=e["T"], v_target=e["v"],
                theta_1e8=th8, tov_mine=tov, tov_pub=e["tov"], r=tov / e["tov"],
                r_band={b: tf.theta_units(thb[b], e["v"])[1] / e["tov"] for b in "BVI"},
                BV_VI_model_reddened=col_model, BV_VI_obs=col_obs, obs=mo, obs_err=so,
                converged=[r[4] for r in rows], wall_min=[round(r[5] / 60, 1) for r in rows])


if __name__ == "__main__":
    out = {}
    for tag in EPOCHS:
        mdir = f"{RES}/models_s1p" if S1P else (f"{RES}/models" if tag.startswith("cs") else f"{RES}/models_em")
        r = evaluate(tag, mdir)
        if r:
            out[tag] = r
            print(f"{tag}: N={r['n_models']} brk={r['bracketed']} Tph={r['T_ph_models']} (tgt {r['T_target']}) "
                  f"vph={r['v_ph_models']} (tgt {r['v_target']}) Theta/v mine={r['tov_mine']:.3f} pub={r['tov_pub']:.3f} "
                  f"r={r['r']:.3f} r_cons={r['r_consistent']:.3f} (v_model {r['v_ph_model_at_T']:.0f}) bands={ {k: round(v, 3) for k, v in r['r_band'].items()} } "
                  f"B-V,V-I model={tuple(round(x, 3) for x in r['BV_VI_model_reddened'])} obs={tuple(round(x, 3) for x in r['BV_VI_obs'])}")
    for tag, r in out.items():
        b = r["s1b"]
        if b:
            print(f"  S1b {tag}: T_inner={b['T_inner']:.0f} T_ph={b['T_ph']:.0f} (V20/C23 {r['T_target']}) v_ph_model={b['v_ph_model']:.0f} "
                  f"r={b['r']:.3f} r_cons={b['r_consistent']:.3f} bands={ {k: round(v, 3) for k, v in b['r_band'].items()} } extrap={b['colour_extrapolation_mag']:.3f} "
                  f"V-I model={b['VI_model']:.3f} obs={b['VI_obs']:.3f}")
    json.dump(out, open(f"{RES}/killtest_s1p.json" if S1P else f"{RES}/killtest_s1.json", "w"), indent=1, default=float)
    for name, keys in (("PRIMARY S1b", ("cs_e1", "cs_e2", "cs_e3")), ("SECOND S1b", ("em_1", "em_2", "em_3"))):
        rb = [out[k]["s1b"]["r"] for k in keys if k in out and out[k]["s1b"]]
        if rb:
            print(name, "<r> =", round(float(np.mean(rb)), 3), "max|r-1| =", round(float(np.max(np.abs(np.array(rb) - 1))), 3), "N =", len(rb))
    prim = [out[k]["r"] for k in ("cs_e1", "cs_e2", "cs_e3") if k in out]
    if prim:
        print("PRIMARY (2005cs, C23): <r> =", round(float(np.mean(prim)), 3), "max|r-1| =", round(float(np.max(np.abs(np.array(prim) - 1))), 3), "N =", len(prim))
    sec = [out[k]["r"] for k in ("em_1", "em_2", "em_3") if k in out]
    if sec:
        print("SECOND (1999em, V20): <r> =", round(float(np.mean(sec)), 3), "max|r-1| =", round(float(np.max(np.abs(np.array(sec) - 1))), 3), "N =", len(sec))
