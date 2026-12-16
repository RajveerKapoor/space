"""Attack B kill test, coordinator-session version (adapted from attacks/B/mfede_fit.py, written by session B).

Model: N-field axion EDE (n = 3, V ~ (1 - cos theta)^3), computed with mAxiCLASS @ b5a3af98
(github.com/marcobeIIa/mAxiCLASS, the code of Bella, Poulin, Vagnozzi & Knox, arXiv:2604.13535), built into
/home/user/ext/maxiclass_build/python (isolated from the system classy 3.4.5.0).
Likelihoods: exactly those of rk-5/code/cmb_pipeline.py (Planck-cut lite + low-l TT + tau prior, ACT DR6 lite,
SPT-3G D1 lite, DESI DR2 BAO, Pantheon+ with M_B profiled analytically, optional SH0ES M_B prior), plus the
pre-registered BBN prior on omega_b (PREREG.md section 1).

Changes from mfede_fit.py (all numerical, none to data or criteria):
  * lensed C_l computed to l = LMAXC (default 6500; ACT DR6 lite windows end at l = 6325, SPT-3G D1 at l < 4000,
    Planck lite is cut at l < 1000) and zero-padded to l = 9000 for the likelihood interfaces;
  * shooting tolerances and background sampling as the authors' own driver (maxiCLASSy.py);
  * the 4 calibration nuisances are profiled at every Boltzmann call (cheap, C_l cached), and the outer
    minimisation over the 6 + 2N expensive parameters uses a derivative-free trust-region quadratic model
    (Py-BOBYQA) instead of finite-difference L-BFGS-B, followed by an L-BFGS-B/Powell polish (pre-registered
    minimiser family, used last);
  * fields with f < 1e-5 are dropped from the CLASS input (f = 0 is LCDM).

Usage: python mfede_local.py CONFIG.json     (see run configs in results_local/)
"""
import os, sys, json, time

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/home/user/ext/maxiclass_build/python")
sys.path.insert(0, "/home/user/space/rk-5/code")
import numpy as np
import classy

assert "maxiclass_build" in classy.__file__, classy.__file__
from cobaya.theory import Theory
from cobaya.model import get_model
from scipy.optimize import minimize
import cmb_pipeline as cp

OUT = "/home/user/space/rk-5/attacks/B/results_local/"
os.makedirs(OUT, exist_ok=True)
LMAX_LIK = 9000
BINS = {1: [(3.0, 4.5)], 2: [(3.0, 3.75), (3.75, 4.5)], 3: [(3.0, 3.75), (3.75, 4.125), (4.125, 4.5)]}
BBN = {"primat": (0.02218, 0.00055), "std": (0.02236, 0.00036)}
U2 = (69.1, 1.1)
SHOOT = {"do_shooting": "yes", "do_shooting_mscf": "yes", "tol_shooting_deltax": 0.01, "tol_shooting_deltaF": 0.01,
         "background_Nloga": 100000}
COSMO = ["omega_b", "omega_cdm", "H0", "logA", "n_s", "tau"]
NUIS = ["A_act", "P_act", "Tcal", "Ecal"]
SCALE = dict(omega_b=1.5e-4, omega_cdm=1.5e-3, H0=0.6, logA=0.012, n_s=0.004, tau=0.006,
             A_act=0.003, P_act=0.005, Tcal=0.004, Ecal=0.008)
for _k in range(3):
    SCALE[f"f{_k + 1}"] = 0.02
    SCALE[f"lzc{_k + 1}"] = 0.1
    SCALE[f"th{_k + 1}"] = 0.2
CFG = {}


def lzc_to_log10ac(lzc):
    return -np.log10(1 + 10 ** lzc)


def class_input(p, cfg=None):
    cfg = CFG if cfg is None else cfg
    out = cfg.get("output", "tCl,pCl,lCl")
    d = {"output": out, "lensing": "yes", "l_max_scalars": cfg.get("lmaxc", 6500), "non linear": "halofit",
         "accurate_lensing": 1, "delta_l_max": cfg.get("delta_l_max", 1000),
         "omega_b": p["omega_b"], "omega_cdm": p["omega_cdm"], "H0": p["H0"], "A_s": 1e-10 * np.exp(p["logA"]),
         "n_s": p["n_s"], "tau_reio": p["tau"], "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611}
    if "mPk" in out:
        d.update({"P_k_max_1/Mpc": 10.0, "z_max_pk": 5.0})
    d.update(cfg.get("class_extra", {}))
    if cfg.get("model") == "mfede":
        n = cfg["nfield"]
        keep = [k for k in range(n) if p[f"f{k + 1}"] > 1e-5]
        if keep:
            th = [p.get(f"th{k + 1}", 2.8) if cfg.get("free_theta") else cfg.get("theta_i", 2.8) for k in keep]
            d.update({"N_mscf": len(keep), "n_axion_mscf": ",".join(["3"] * len(keep)),
                      "fraction_maxion_ac": ",".join(f"{p[f'f{k + 1}']:.8g}" for k in keep),
                      "log10_maxion_ac": ",".join(f"{lzc_to_log10ac(p[f'lzc{k + 1}']):.8g}" for k in keep),
                      "theta_ini_mscf": ",".join(f"{x:.8g}" for x in th),
                      "theta_prime_ini_mscf": ",".join(["0"] * len(keep)), **SHOOT})
    return d


class Box:
    key = None
    cosmo = None
    err = None
    ncalls = 0
    tclass = 0.0


BX = Box()


def run_class(p):
    key = tuple(np.round([float(p[k]) for k in sorted(p) if k not in NUIS], 12))
    if key == BX.key:
        if BX.err:
            raise RuntimeError(BX.err)
        return BX.cosmo
    if BX.cosmo is not None:
        BX.cosmo.struct_cleanup()
    c = classy.Class()
    c.set(class_input(p))
    BX.key, BX.cosmo, BX.err = key, c, None
    t = time.time()
    try:
        c.compute()
    except Exception as e:
        BX.err = str(e)[:500]
        raise
    finally:
        BX.ncalls += 1
        BX.tclass += time.time() - t
    return c


def cl_dict(c, lmax_lik=LMAX_LIK):
    cl = c.lensed_cl(CFG.get("lmaxc", 6500))
    lmc = len(cl["ell"]) - 1
    ell = np.arange(lmax_lik + 1)
    fac = np.zeros(lmax_lik + 1)
    fac[2:] = ell[2:] * (ell[2:] + 1) / (2 * np.pi) * (2.7255e6) ** 2
    out = {"ell": ell}
    for s in ("tt", "ee", "bb", "te"):
        a = np.zeros(lmax_lik + 1)
        a[:lmc + 1] = cl[s]
        out[s] = a * fac
    return out


def make_theory(pnames):
    class LiteClass(Theory):
        params = {k: None for k in pnames}

        def get_can_provide(self):
            return ["Cl"]

        def must_provide(self, **req):
            return {}

        def calculate(self, state, want_derived=True, **pv):
            state["Cl"] = cl_dict(run_class(pv))

        def get_Cl(self, ell_factor=False, units="FIRASmuK2"):
            return cp.LiteCamb.get_Cl(self, ell_factor=ell_factor, units=units)

    return LiteClass


def build_cmb(pnames, no_spt=False):
    import spt_candl_data, candl.interface
    lk = {"planck_2018_lowl.TT": None,
          "act_dr6_cmbonly.PlanckActCut": {"dataset_params": {"use_cl": "tt te ee", "lmin_cuts": "0 0 0",
                                                              "lmax_cuts": "1000 600 600"},
                                           "params": {"A_planck": {"value": "lambda A_act: A_act"}}},
          "act_dr6_cmbonly": None,
          "spt": {"external": candl.interface.CandlCobayaLikelihood, "data_set_file": spt_candl_data.SPT3G_D1_TnE,
                  "variant": "lite", "clear_internal_priors": False, "feedback": False}}
    prm = {k: {"prior": {"min": -1e3, "max": 1e3}} for k in pnames}
    prm.update({"A_act": {"prior": {"min": 0.5, "max": 1.5}}, "P_act": {"prior": {"min": 0.9, "max": 1.1}},
                "Tcal": {"prior": {"min": 0.8, "max": 1.2}}, "Ecal": {"prior": {"min": 0.8, "max": 1.2}}})
    if no_spt:
        lk.pop("spt"); prm.pop("Tcal"); prm.pop("Ecal")
    return get_model({"theory": {"lite": {"external": make_theory(pnames)}}, "likelihood": lk, "params": prm,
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


def late_chi2(c, d, cfg):
    """Everything except the CMB likelihoods and the calibration prior."""
    bg = Bg(c)
    chi = {"bao": cp.chi2_bao(bg)}
    chi["sn"], M = cp.chi2_sn(bg, cfg.get("ladder", False))
    chi["tau_prior"] = ((d["tau"] - 0.0566) / 0.0058) ** 2
    b0, bs = BBN[cfg.get("bbn_arm", "primat")]
    chi["bbn"] = ((d["omega_b"] - b0) / bs) ** 2
    chi["u2"] = ((d["H0"] - U2[0]) / U2[1]) ** 2
    age = c.age()
    chi["age"] = ((age - cp.AGE[0]) / cp.AGE[1]) ** 2
    chi["h0pin"] = ((d["H0"] - cfg["h0_pin"]) / 0.05) ** 2 if cfg.get("h0_pin") else 0.0
    used = chi["bao"] + chi["sn"] + chi["tau_prior"] + chi["h0pin"]
    used += sum(chi[k] for k, flag in (("bbn", "bbn"), ("u2", "u2"), ("age", "ages")) if cfg.get(flag))
    return used, chi, dict(M_B=M, age_Gyr=age, rdrag=c.rs_drag(), Om=c.Omega_m(), H0_derived=c.h() * 100)


class Objective:
    def __init__(self, cfg):
        self.cfg = cfg
        n = cfg.get("nfield", 0) if cfg["model"] == "mfede" else 0
        ede = [f"f{k + 1}" for k in range(n)] + [f"lzc{k + 1}" for k in range(n)]
        if cfg.get("free_theta"):
            ede += [f"th{k + 1}" for k in range(n)]
        self.pnames = COSMO + ede
        self.cmb = build_cmb(self.pnames, cfg.get("no_spt", False))
        self.nuis = [k for k in NUIS if not (cfg.get("no_spt") and k in ("Tcal", "Ecal"))]
        self.nuis_val = {k: cfg.get("x0", {}).get(k, 1.0) for k in self.nuis}
        self.lim = dict(tau=(0.01, 0.12), H0=(55.0, 85.0), omega_b=(0.019, 0.026), omega_cdm=(0.09, 0.16),
                        logA=(2.8, 3.3), n_s=(0.9, 1.05))
        for k in range(n):
            self.lim[f"f{k + 1}"] = (0.0, 0.3)
            self.lim[f"lzc{k + 1}"] = BINS[n][k]
            self.lim[f"th{k + 1}"] = (0.5, 3.05)
        self.best = {"f": np.inf}
        self.nev = 0
        self.log = open(OUT + f"{cfg['tag']}.log", "a")

    def cmb_chi2(self, d):
        lls = self.cmb.loglikes({**d})[0]
        if not np.all(np.isfinite(lls)):
            raise RuntimeError("non-finite CMB loglike")
        tot = -2 * float(np.sum(lls)) + ((d["A_act"] - 1) / 0.003) ** 2
        return tot, lls

    def profile_nuis(self, d):
        """Minimise CMB chi2 + calibration prior over the 4 nuisances at fixed (cached) C_l."""
        names = self.nuis
        sc = np.array([SCALE[k] for k in names])
        x0 = np.array([self.nuis_val[k] for k in names])

        def g(z):
            dd = dict(d); dd.update(dict(zip(names, x0 + z * sc)))
            try:
                return self.cmb_chi2(dd)[0]
            except Exception:
                return 1e10

        r = minimize(g, np.zeros(len(names)), method="L-BFGS-B", options=dict(eps=1e-3, ftol=1e-12, gtol=1e-7))
        r2 = minimize(g, r.x, method="Powell", options=dict(xtol=1e-3, ftol=1e-9))
        z = r2.x if r2.fun <= r.fun else r.x
        nv = dict(zip(names, x0 + z * sc))
        return nv

    def evaluate(self, d):
        """d: dict of expensive params. Returns total chi2 and info (nuisances profiled)."""
        for k, (lo, hi) in self.lim.items():
            if k in d and not (lo <= d[k] <= hi):
                return 1e10, {"err": f"bound {k}"}
        dd = dict(d); dd.update(self.nuis_val)
        try:
            self.cmb_chi2(dd)  # triggers the Boltzmann call
        except Exception as e:
            return 1e10, {"err": (BX.err or str(e))[:200]}
        nv = self.profile_nuis(d)
        dd = dict(d); dd.update(nv)
        tot_cmb, lls = self.cmb_chi2(dd)
        c = BX.cosmo
        late, chi, der = late_chi2(c, dd, self.cfg)
        tot = tot_cmb + late
        info = dict(tot=tot, cmb=-2 * float(np.sum(lls)), cal_prior=((dd["A_act"] - 1) / 0.003) ** 2, **chi,
                    **{f"cmb_{nm}": -2 * float(l) for nm, l in zip(self.cmb.likelihood.keys(), lls)}, **der, **dd)
        if tot < self.best["f"]:
            self.nuis_val = nv
        return tot, info

    def record(self, tot, info):
        self.nev += 1
        rec = {k: (float(v) if isinstance(v, (float, int, np.floating)) else v) for k, v in info.items()}
        rec["nev"] = self.nev
        rec["t"] = time.time()
        self.log.write(json.dumps(rec) + "\n"); self.log.flush()
        if tot < self.best["f"]:
            self.best = {"f": tot, "info": info}


def fit(cfg):
    CFG.clear(); CFG.update(cfg)
    obj = Objective(cfg)
    n = cfg.get("nfield", 0) if cfg["model"] == "mfede" else 0
    base = dict(omega_b=0.02240, omega_cdm=0.1195, H0=68.0, logA=3.045, n_s=0.970, tau=0.054)
    for k in range(n):
        lo, hi = BINS[n][k]
        base.update({f"f{k + 1}": 0.05, f"lzc{k + 1}": 0.5 * (lo + hi), f"th{k + 1}": 2.8})
    base.update({k: v for k, v in cfg.get("x0", {}).items() if k in obj.pnames})
    fix = list(cfg.get("fix", []))
    free = [k for k in obj.pnames if k not in fix]
    fixed = {k: base[k] for k in fix}
    sc = np.array([SCALE[k] for k in free])
    p0 = np.array([base[k] for k in free])

    def to_d(z):
        d = dict(zip(free, p0 + z * sc)); d.update(fixed)
        return d

    def f(z):
        tot, info = obj.evaluate(to_d(np.asarray(z, float)))
        obj.record(tot, info)
        if cfg.get("verbose", True) and obj.nev % 5 == 0:
            print(f"[{cfg['tag']}] nev {obj.nev} best {obj.best['f']:.3f} nclass {BX.ncalls} "
                  f"tclass/call {BX.tclass / max(BX.ncalls, 1):.1f}s", flush=True)
        return tot

    lo = np.array([((obj.lim[k][0] - base[k]) / SCALE[k]) if k in obj.lim else -40.0 for k in free])
    hi = np.array([((obj.lim[k][1] - base[k]) / SCALE[k]) if k in obj.lim else 40.0 for k in free])
    lo = np.maximum(lo, -40.0); hi = np.minimum(hi, 40.0)
    t0 = time.time()
    import pybobyqa
    z0 = np.clip(np.zeros(len(free)), lo + 1e-9, hi - 1e-9)
    r = pybobyqa.solve(f, z0, bounds=(lo, hi), rhobeg=cfg.get("rhobeg", 1.0), rhoend=cfg.get("rhoend", 0.02),
                       maxfun=cfg.get("maxfun", 250), scaling_within_bounds=False,
                       objfun_has_noise=False, seek_global_minimum=False, print_progress=False)
    zb = np.asarray(r.x, float)
    if cfg.get("polish", True):
        r2 = minimize(f, zb, method="Powell", bounds=list(zip(lo, hi)),
                      options=dict(xtol=0.02, ftol=1e-4, maxfev=cfg.get("maxfev_polish", 120)))
    out = dict(config=cfg, minutes=(time.time() - t0) / 60, nev=obj.nev, nclass=BX.ncalls,
               bobyqa_msg=str(r.msg), **{k: (float(v) if isinstance(v, (float, int, np.floating)) else v)
                                         for k, v in obj.best["info"].items()})
    json.dump(out, open(OUT + f"best_{cfg['tag']}.json", "w"), indent=1)
    print("FINAL", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()
                               if k != "config"}), flush=True)
    return out


if __name__ == "__main__":
    fit(json.load(open(sys.argv[1])))
