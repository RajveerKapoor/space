"""Pre-registered validation of mAxiCLASS against CAMB (PREREG.md section 1):
LCDM CMB chi2 within 0.5, single-field EDE CMB chi2 within 1.0 at a reference point, same likelihood stack.
Also checks the fast accuracy settings (l_max 6500) against a high-accuracy mAxiCLASS run (l_max 9000, mPk)."""
import os, sys, json, time

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import mfede_local as M
import camb
from camb.dark_energy import EarlyQuintessence
from cobaya.theory import Theory
from cobaya.model import get_model
import cmb_pipeline as cp

FEED = {"cl": None}


class Feed(Theory):
    params = {k: None for k in M.COSMO}

    def get_can_provide(self):
        return ["Cl"]

    def must_provide(self, **req):
        return {}

    def calculate(self, state, want_derived=True, **pv):
        state["Cl"] = {k: v.copy() for k, v in FEED["cl"].items()}

    def get_Cl(self, ell_factor=False, units="FIRASmuK2"):
        return cp.LiteCamb.get_Cl(self, ell_factor=ell_factor, units=units)


def build_feed_model():
    import spt_candl_data, candl.interface
    lk = {"planck_2018_lowl.TT": None,
          "act_dr6_cmbonly.PlanckActCut": {"dataset_params": {"use_cl": "tt te ee", "lmin_cuts": "0 0 0",
                                                              "lmax_cuts": "1000 600 600"},
                                           "params": {"A_planck": {"value": "lambda A_act: A_act"}}},
          "act_dr6_cmbonly": None,
          "spt": {"external": candl.interface.CandlCobayaLikelihood, "data_set_file": spt_candl_data.SPT3G_D1_TnE,
                  "variant": "lite", "clear_internal_priors": False, "feedback": False}}
    prm = {k: {"prior": {"min": -1e3, "max": 1e3}} for k in M.COSMO}
    prm.update({"A_act": {"prior": {"min": 0.5, "max": 1.5}}, "P_act": {"prior": {"min": 0.9, "max": 1.1}},
                "Tcal": {"prior": {"min": 0.8, "max": 1.2}}, "Ecal": {"prior": {"min": 0.8, "max": 1.2}}})
    return get_model({"theory": {"feed": {"external": Feed}}, "likelihood": lk, "params": prm,
                      "packages_path": cp.PKG})


MODEL = None
CNT = [0]


def chi2_of(cl, p, nuis):
    """CMB chi2 per likelihood for given D_ell dict (muK^2), at fixed nuisances."""
    FEED["cl"] = cl
    CNT[0] += 1
    d = {k: p[k] for k in M.COSMO}
    d["tau"] = p["tau"] + 1e-10 * CNT[0]  # force Cobaya to recompute the (fed) theory
    d.update(nuis)
    lls = MODEL.loglikes(d)[0]
    return {nm: -2 * float(l) for nm, l in zip(MODEL.likelihood.keys(), lls)}


def camb_cl(p, ede=None):
    pars = camb.CAMBparams()
    if ede:
        pars.DarkEnergy = EarlyQuintessence(m=8e-53, f=0.05, n=3, theta_i=ede["theta_i"], use_zc=True,
                                           zc=ede["zc"], fde_zc=ede["fde_zc"])
    pars.set_cosmology(H0=p["H0"], ombh2=p["omega_b"], omch2=p["omega_cdm"], tau=p["tau"], mnu=0.06, nnu=3.044,
                       num_massive_neutrinos=1)
    pars.InitPower.set_params(As=1e-10 * np.exp(p["logA"]), ns=p["n_s"])
    pars.set_for_lmax(9000, lens_potential_accuracy=1)
    pars.NonLinear = camb.model.NonLinear_both
    res = camb.get_results(pars)
    cl = res.get_total_cls(lmax=9000, CMB_unit="muK", raw_cl=False)
    return {"ell": np.arange(cl.shape[0]), "tt": cl[:, 0], "ee": cl[:, 1], "bb": cl[:, 2], "te": cl[:, 3]}, res


def class_cl(p, cfg):
    M.CFG.clear(); M.CFG.update(cfg)
    M.BX.key = None
    c = M.run_class(p)
    return M.cl_dict(c), c


def ede_peak(c):
    bg = c.get_background()
    z = bg["z"]
    keys = [k for k in bg if "scf" in k and "rho" in k]
    rho_tot = bg["(.)rho_tot"]
    rs = [k for k in keys if k.startswith("(.)rho_")]
    rho = sum(bg[k] for k in rs if "mscf" in k or "scf" in k)
    fz = rho / rho_tot
    i = np.argmax(np.where(z > 100, fz, 0))
    return float(z[i]), float(fz[i]), keys


def main():
    global MODEL
    MODEL = build_feed_model()
    out = {}
    ref = json.load(open("/home/user/space/rk-5/results/cmbfit/best_lcdm_L0_A0.json"))
    p = dict(omega_b=ref["ombh2"], omega_cdm=ref["omch2"], H0=ref["H0"], logA=ref["logA"], n_s=ref["ns"],
             tau=ref["tau"])
    nuis = {k: ref[k] for k in M.NUIS}
    fast = dict(model="lcdm", lmaxc=6500, delta_l_max=1000, output="tCl,pCl,lCl")
    slow = dict(model="lcdm", lmaxc=9000, delta_l_max=1800, output="tCl,pCl,lCl,mPk")
    t = time.time(); cl_c, _ = camb_cl(p); tc = time.time() - t
    t = time.time(); cl_f, _ = class_cl(p, fast); tf = time.time() - t
    t = time.time(); cl_s, _ = class_cl(p, slow); ts = time.time() - t
    out["lcdm"] = {"point": p, "nuis": nuis, "camb": chi2_of(cl_c, p, nuis), "class_fast": chi2_of(cl_f, p, nuis),
                   "class_slow": chi2_of(cl_s, p, nuis), "sec": dict(camb=tc, fast=tf, slow=ts)}
    print("LCDM", json.dumps(out["lcdm"]), flush=True)

    # single-field EDE at the CAMB single-field ladder best fit cosmology
    r1 = json.load(open("/home/user/space/rk-5/results/cmbfit/best_ede_L1_A0_r2.json"))
    pe = dict(omega_b=r1["ombh2"], omega_cdm=r1["omch2"], H0=r1["H0"], logA=r1["logA"], n_s=r1["ns"], tau=r1["tau"],
              f1=0.07, lzc1=3.45)
    nuis_e = {k: r1[k] for k in M.NUIS}
    cfg1 = dict(model="mfede", nfield=1, theta_i=2.8, lmaxc=6500, delta_l_max=1000, output="tCl,pCl,lCl")
    cl_m, c = class_cl(pe, cfg1)
    zp, fp, keys = ede_peak(c)
    cl_ms, c2 = class_cl(pe, dict(cfg1, lmaxc=9000, delta_l_max=1800, output="tCl,pCl,lCl,mPk"))
    cl_e, res = camb_cl(pe, ede=dict(theta_i=2.8, zc=zp, fde_zc=fp))
    out["ede1"] = {"point": pe, "peak": dict(z=zp, f=fp, bg_keys=keys), "H0_class": c.h() * 100,
                   "camb": chi2_of(cl_e, pe, nuis_e), "class_fast": chi2_of(cl_m, pe, nuis_e),
                   "class_slow": chi2_of(cl_ms, pe, nuis_e),
                   "rdrag": dict(camb=res.get_derived_params()["rdrag"], cls=c.rs_drag())}
    print("EDE1", json.dumps(out["ede1"]), flush=True)
    for k in ("lcdm", "ede1"):
        o = out[k]
        tot = {s: sum(o[s].values()) for s in ("camb", "class_fast", "class_slow")}
        o["tot"] = tot
        o["d_fast_minus_camb"] = tot["class_fast"] - tot["camb"]
        o["d_fast_minus_slow"] = tot["class_fast"] - tot["class_slow"]
        o["per_lik_fast_minus_camb"] = {n: o["class_fast"][n] - o["camb"][n] for n in o["camb"]}
    out["pass"] = dict(lcdm=abs(out["lcdm"]["d_fast_minus_camb"]) <= 0.5,
                       ede1=abs(out["ede1"]["d_fast_minus_camb"]) <= 1.0)
    json.dump(out, open(M.OUT + "validation.json", "w"), indent=1)
    print("SUMMARY", json.dumps({k: out[k].get("d_fast_minus_camb") for k in ("lcdm", "ede1")}),
          json.dumps({k: out[k].get("d_fast_minus_slow") for k in ("lcdm", "ede1")}), out["pass"], flush=True)


if __name__ == "__main__":
    main()
