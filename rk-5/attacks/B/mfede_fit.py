"""Attack B: joint MAP fits for multi-field axion EDE (mAxiCLASS) with the rk-5 real-likelihood stack.

The likelihoods (Planck-cut lite + low-l TT + tau prior, ACT DR6 lite, SPT-3G D1 lite, DESI DR2, Pantheon+ with M_B
profiled, optional SH0ES M_B prior, BBN omega_b prior, U2 H0 prior, GC-III ages) are those of
rk-5/code/cmb_pipeline.py; only the Boltzmann code changes (classy built from mAxiCLASS, see PREREG.md section 1).

Usage:
  python mfede_fit.py CONFIG.json
CONFIG keys:
  model: "lcdm" | "mfede"          nfield: 1..3        free_theta: bool (C2)
  ladder, bbn, u2, ages: bool      no_spt: bool        h0_pin: null | value (midpoint profile, sigma 0.05)
  x0: dict of start values         fix: list of params held at x0      tag: output tag
  maxiter, maxfev: ints
"""
import os, sys, json, time
import numpy as np

sys.path.insert(0, os.environ.get("MAXICLASS_PY", "/home/user/ext/maxiclass_build/python"))  # built classy first
sys.path.insert(0, "/home/user/space/rk-5/code")
os.environ.setdefault("OMP_NUM_THREADS", "4")

import classy  # mAxiCLASS build (checked at start-up: must expose N_mscf)
from cobaya.theory import Theory
from cobaya.model import get_model
from scipy.optimize import minimize
import cmb_pipeline as cp  # late-time likelihood data + constants (BAO, SN, M_B prior, ages)

OUT = "/home/user/space/rk-5/attacks/B/results/"
os.makedirs(OUT, exist_ok=True)
LMAX = 9000
BINS = {1: [(3.0, 4.5)], 2: [(3.0, 3.75), (3.75, 4.5)], 3: [(3.0, 3.75), (3.75, 4.125), (4.125, 4.5)]}
BBN = (0.02218, 0.00055)
U2 = (69.1, 1.1)

COSMO = ["omega_b", "omega_cdm", "H0", "logA", "n_s", "tau"]
NUIS = ["A_act", "P_act", "Tcal", "Ecal"]
SCALE = dict(omega_b=1.5e-4, omega_cdm=1.5e-3, H0=0.5, logA=0.012, n_s=0.004, tau=0.006, A_act=0.003, P_act=0.005,
             Tcal=0.004, Ecal=0.008)
for k in range(3):
    SCALE[f"f{k+1}"] = 0.02
    SCALE[f"lzc{k+1}"] = 0.1
    SCALE[f"th{k+1}"] = 0.2


class Box:
    key = None
    cosmo = None
    err = None


BX = Box()
CFG = {}


def class_input(p):
    d = {"output": "tCl,pCl,lCl,mPk", "lensing": "yes", "l_max_scalars": LMAX, "non linear": "halofit",
         "omega_b": p["omega_b"], "omega_cdm": p["omega_cdm"], "H0": p["H0"], "A_s": 1e-10 * np.exp(p["logA"]),
         "n_s": p["n_s"], "tau_reio": p["tau"], "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
         "P_k_max_1/Mpc": 10.0, "z_max_pk": 5.0,
         # accuracy for ACT/SPT multipoles (validated against CAMB in validate.py)
         "accurate_lensing": 1, "delta_l_max": 1800}
    if CFG.get("model") == "mfede":
        n = CFG["nfield"]
        f = [p[f"f{k+1}"] for k in range(n)]
        if max(f) > 1e-5:
            th = [p.get(f"th{k+1}", 2.8) if CFG.get("free_theta") else 2.8 for k in range(n)]
            d.update({"N_mscf": n, "n_axion_mscf": ",".join(["3"] * n),
                      "fraction_maxion_ac": ",".join(f"{max(x, 1e-6):.8g}" for x in f),
                      # mAxiCLASS takes log10(a_c) = -log10(1 + z_c)
                      "log10_maxion_ac": ",".join(f"{-np.log10(1 + 10 ** p[f'lzc{k+1}']):.8g}" for k in range(n)),
                      "theta_ini_mscf": ",".join(f"{x:.8g}" for x in th),
                      "theta_prime_ini_mscf": ",".join(["0"] * n),
                      "do_shooting": "yes", "do_shooting_mscf": "yes"})
    return d


def run_class(p):
    key = tuple(np.round([p[k] for k in sorted(p) if k not in NUIS], 12))
    if key == BX.key:
        if BX.err:
            raise RuntimeError(BX.err)
        return BX.cosmo
    if BX.cosmo is not None:
        BX.cosmo.struct_cleanup()
    c = classy.Class()
    c.set(class_input(p))
    BX.key, BX.cosmo, BX.err = key, c, None
    try:
        c.compute()
    except Exception as e:
        BX.err = str(e)
        raise
    return c


class LiteClass(Theory):
    params = None

    def initialize(self):
        self.params = {k: None for k in PNAMES}

    def get_can_provide(self):
        return ["Cl"]

    def must_provide(self, **req):
        return {}

    def calculate(self, state, want_derived=True, **pv):
        c = run_class(pv)
        cl = c.lensed_cl(LMAX)
        ell = cl["ell"]
        Tcmb2 = (2.7255e6) ** 2
        fac = np.zeros_like(ell, float)
        fac[2:] = ell[2:] * (ell[2:] + 1) / (2 * np.pi) * Tcmb2  # -> D_ell in muK^2
        state["Cl"] = {"ell": ell, "tt": cl["tt"] * fac, "ee": cl["ee"] * fac, "bb": cl["bb"] * fac,
                       "te": cl["te"] * fac}

    def get_Cl(self, ell_factor=False, units="FIRASmuK2"):
        return cp.LiteCamb.get_Cl(self, ell_factor=ell_factor, units=units)


def build_cmb():
    import spt_candl_data, candl.interface
    lk = {"planck_2018_lowl.TT": None,
          "act_dr6_cmbonly.PlanckActCut": {"dataset_params": {"use_cl": "tt te ee", "lmin_cuts": "0 0 0",
                                                              "lmax_cuts": "1000 600 600"},
                                           "params": {"A_planck": {"value": "lambda A_act: A_act"}}},
          "act_dr6_cmbonly": None,
          "spt": {"external": candl.interface.CandlCobayaLikelihood, "data_set_file": spt_candl_data.SPT3G_D1_TnE,
                  "variant": "lite", "clear_internal_priors": False, "feedback": False}}
    prm = {k: {"prior": {"min": -1e3, "max": 1e3}} for k in PNAMES}
    prm.update({"A_act": {"prior": {"min": 0.5, "max": 1.5}}, "P_act": {"prior": {"min": 0.9, "max": 1.1}},
                "Tcal": {"prior": {"min": 0.8, "max": 1.2}}, "Ecal": {"prior": {"min": 0.8, "max": 1.2}}})
    if CFG.get("no_spt"):
        lk.pop("spt"); prm.pop("Tcal"); prm.pop("Ecal")
    return get_model({"theory": {"lite": {"external": LiteClass}}, "likelihood": lk, "params": prm,
                      "packages_path": cp.PKG})


class Bg:
    """Adapter so cmb_pipeline.chi2_bao / chi2_sn work with a classy object."""

    def __init__(self, c):
        self.c = c

    def get_derived_params(self):
        return {"rdrag": self.c.rs_drag(), "age": self.c.age()}

    def comoving_radial_distance(self, z):
        z = np.atleast_1d(z)
        return np.array([self.c.angular_distance(x) * (1 + x) for x in z])

    def hubble_parameter(self, z):
        z = np.atleast_1d(z)
        return np.array([self.c.Hubble(x) * 299792.458 for x in z])


def main(cfg):
    global PNAMES
    CFG.update(cfg)
    n = cfg.get("nfield", 0) if cfg["model"] == "mfede" else 0
    ede = [f"f{k+1}" for k in range(n)] + [f"lzc{k+1}" for k in range(n)]
    if cfg.get("free_theta"):
        ede += [f"th{k+1}" for k in range(n)]
    PNAMES = COSMO + ede
    cmb = build_cmb()
    nuis = [k for k in NUIS if not (cfg.get("no_spt") and k in ("Tcal", "Ecal"))]
    base = dict(omega_b=0.02240, omega_cdm=0.1195, H0=68.0, logA=3.050, n_s=0.968, tau=0.058, A_act=1.0, P_act=1.0,
                Tcal=1.0, Ecal=1.0)
    for k in range(n):
        lo, hi = BINS[n][k]
        base.update({f"f{k+1}": 0.05, f"lzc{k+1}": 0.5 * (lo + hi), f"th{k+1}": 2.8})
    base.update(cfg.get("x0", {}))
    fix = list(cfg.get("fix", []))
    allp = [k for k in PNAMES + nuis if k not in fix]
    fixed = {k: base[k] for k in fix}
    lim = dict(tau=(0.01, 0.12), H0=(55, 85))
    for k in range(n):
        lim[f"f{k+1}"] = (0.0, 0.3)
        lim[f"lzc{k+1}"] = BINS[n][k]
        lim[f"th{k+1}"] = (0.5, 3.05)
    sc = np.array([SCALE[k] for k in allp])
    p0 = np.array([base[k] for k in allp])
    tag = cfg.get("tag", "run")
    log = open(OUT + f"{tag}.log", "a")
    best = {"f": np.inf}

    def full(x):
        d = dict(zip(allp, x)); d.update(fixed)
        for k, (lo, hi) in lim.items():
            if k in d and not (lo <= d[k] <= hi):
                return 1e10, {}
        try:
            lls = cmb.loglikes(dict(d))[0]
        except Exception:
            return 1e10, {}
        if not np.all(np.isfinite(lls)):
            return 1e10, {}
        c = BX.cosmo
        bg = Bg(c)
        chi = dict(cmb=-2 * float(np.sum(lls)))
        chi.update({f"cmb_{nm}": -2 * float(l) for nm, l in zip(cmb.likelihood.keys(), lls)})
        chi["bao"] = cp.chi2_bao(bg)
        chi["sn"], M = cp.chi2_sn(bg, cfg.get("ladder", False))
        chi["tau_prior"] = ((d["tau"] - 0.0566) / 0.0058) ** 2
        chi["cal_prior"] = ((d["A_act"] - 1) / 0.003) ** 2
        chi["bbn"] = ((d["omega_b"] - BBN[0]) / BBN[1]) ** 2
        chi["u2"] = ((d["H0"] - U2[0]) / U2[1]) ** 2
        age = c.age()
        chi["age"] = ((age - cp.AGE[0]) / cp.AGE[1]) ** 2
        chi["h0pin"] = ((d["H0"] - cfg["h0_pin"]) / 0.05) ** 2 if cfg.get("h0_pin") else 0.0
        tot = chi["cmb"] + chi["bao"] + chi["sn"] + chi["tau_prior"] + chi["cal_prior"] + chi["h0pin"]
        tot += sum(chi[k] for k, flag in (("bbn", "bbn"), ("u2", "u2"), ("age", "ages")) if cfg.get(flag))
        info = dict(tot=tot, **chi, M_B=M, age_Gyr=age, rdrag=c.rs_drag(), S8=c.sigma8() * np.sqrt(
            c.Omega_m() / 0.3), Om=c.Omega_m(), **d)
        return tot, info

    def f(xs):
        tot, info = full(p0 + xs * sc)
        if tot < best["f"]:
            best.update(f=tot, info=info)
            log.write(json.dumps({k: float(v) for k, v in info.items()}) + "\n"); log.flush()
        return tot

    bnds = [((lim[k][0] - base[k]) / SCALE[k], (lim[k][1] - base[k]) / SCALE[k]) if k in lim else (None, None)
            for k in allp]
    t = time.time()
    r = minimize(f, np.zeros(len(allp)), method="L-BFGS-B", bounds=bnds,
                 options=dict(eps=0.05, maxiter=cfg.get("maxiter", 60), ftol=1e-8, gtol=1e-4))
    minimize(f, r.x, method="Powell", bounds=bnds, options=dict(xtol=0.02, ftol=1e-5, maxfev=cfg.get("maxfev", 500)))
    out = dict(config=cfg, minutes=(time.time() - t) / 60, **{k: float(v) for k, v in best["info"].items()})
    json.dump(out, open(OUT + f"best_{tag}.json", "w"), indent=1)
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()}))


if __name__ == "__main__":
    main(json.load(open(sys.argv[1])))
