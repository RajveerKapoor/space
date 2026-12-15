"""Joint fit with real likelihoods: LCDM or axion-like EDE (CAMB EarlyQuintessence, n = 3).

Data (labelled "CMB-lite"):
  Planck 2018 plik-lite, cut at the ACT multipoles (TT < 1000, TE/EE < 600; ACT's PlanckActCut), plus Planck 2018
    low-l TT, plus a tau prior N(0.0566, 0.0058) in place of Sroll2 low-l EE;
  ACT DR6 CMB-only lite (Jense et al.; LAMBDA data), with the ACT calibration prior N(1, 0.003) and A_planck = A_act;
  SPT-3G D1 T&E lite (candl + spt_candl_data, internal Tcal/Ecal priors);
  DESI DR2 BAO (Gaussian, 13 points); Pantheon+ (no calibrators, zHD > 0.01) with M_B profiled analytically;
  optional ladder: M_B ~ N(-19.253, 0.027) (SH0ES R22, as in the H0 World Cup);
  optional ages: t_U ~ N(13.57, 0.275) Gyr (Valcin+25 GC-III, stat (+) sys).
Differences from published analyses: Recfast instead of CosmoRec; Planck 2018 lite instead of PR4; tau prior instead
of Sroll2; default CAMB accuracy with lens_potential_accuracy = 1. Each is checked or flagged in RESULTS.

Usage: python cmb_pipeline.py MODEL LADDER AGES [x0json]   (MODEL in {lcdm, ede}; LADDER, AGES in {0, 1})
"""
import os, sys, json, time
import numpy as np, pandas as pd
import camb
from camb.dark_energy import EarlyQuintessence
from cobaya.theory import Theory
from cobaya.model import get_model
from scipy.optimize import minimize

PKG = "/home/user/cosmo_packages"
D4 = "/home/user/space/rk-4/data/"
OUT = "/home/user/space/rk-5/results/cmbfit/"
os.makedirs(OUT, exist_ok=True)
LMAX = 9000

COSMO = ["ombh2", "omch2", "theta100", "logA", "ns", "tau"]
EDEP = ["fede", "log10zc", "thetai"]
NUIS = ["A_act", "P_act", "Tcal", "Ecal"]
SCALE = dict(ombh2=1.5e-4, omch2=1.5e-3, theta100=3e-4, logA=0.012, ns=0.004, tau=0.006, fede=0.02, log10zc=0.1,
             thetai=0.2, A_act=0.003, P_act=0.005, Tcal=0.004, Ecal=0.008)


class State:
    key = None
    res = None
    H0 = None


ST = State()


def camb_results(p):
    key = tuple(np.round([p[k] for k in COSMO + EDEP if k in p], 12))
    if key == ST.key:
        return ST.res
    pars = camb.CAMBparams()
    if p.get("fede", 0) > 1e-5:
        pars.DarkEnergy = EarlyQuintessence(m=8e-53, f=0.05, n=3, theta_i=p["thetai"], use_zc=True,
                                           zc=10 ** p["log10zc"], fde_zc=p["fede"])
    pars.set_cosmology(thetastar=p["theta100"] / 100, ombh2=p["ombh2"], omch2=p["omch2"], tau=p["tau"], mnu=0.06,
                       nnu=3.044, num_massive_neutrinos=1)
    pars.InitPower.set_params(As=1e-10 * np.exp(p["logA"]), ns=p["ns"])
    pars.set_for_lmax(LMAX, lens_potential_accuracy=1)
    pars.NonLinear = camb.model.NonLinear_both
    res = camb.get_results(pars)
    ST.key, ST.res, ST.H0 = key, res, pars.H0
    return res


class LiteCamb(Theory):
    params = {k: None for k in COSMO + EDEP}

    def get_can_provide(self):
        return ["Cl"]

    def must_provide(self, **req):
        return {}

    def calculate(self, state, want_derived=True, **pv):
        res = camb_results(pv)
        cl = res.get_total_cls(lmax=LMAX, CMB_unit="muK", raw_cl=False)  # D_ell in muK^2, T_cmb = 2.7255 K
        state["Cl"] = {"ell": np.arange(cl.shape[0]), "tt": cl[:, 0], "ee": cl[:, 1], "bb": cl[:, 2], "te": cl[:, 3]}

    def get_Cl(self, ell_factor=False, units="FIRASmuK2"):
        c = self.current_state["Cl"]
        if ell_factor:
            return {k: v.copy() for k, v in c.items()}  # copies: candl renames keys in place
        ell = c["ell"]
        f = np.zeros_like(ell, float)
        f[2:] = 2 * np.pi / (ell[2:] * (ell[2:] + 1))
        return {k: (v * f if k != "ell" else v) for k, v in c.items()}


def build_cmb_model():
    import spt_candl_data, candl.interface
    info = {
        "theory": {"lite": {"external": LiteCamb}},
        "likelihood": {
            "planck_2018_lowl.TT": None,
            "act_dr6_cmbonly.PlanckActCut": {"dataset_params": {"use_cl": "tt te ee", "lmin_cuts": "0 0 0",
                                                                "lmax_cuts": "1000 600 600"},
                                             "params": {"A_planck": {"value": "lambda A_act: A_act"}}},
            "act_dr6_cmbonly": None,
            "spt": {"external": candl.interface.CandlCobayaLikelihood, "data_set_file": spt_candl_data.SPT3G_D1_TnE,
                    "variant": "lite", "clear_internal_priors": False, "feedback": False},
        },
        "params": {**{k: {"prior": {"min": -1e3, "max": 1e3}} for k in COSMO + EDEP},
                   "A_act": {"prior": {"min": 0.5, "max": 1.5}}, "P_act": {"prior": {"min": 0.9, "max": 1.1}},
                   "Tcal": {"prior": {"min": 0.8, "max": 1.2}}, "Ecal": {"prior": {"min": 0.8, "max": 1.2}}},
        "packages_path": PKG,
    }
    if os.environ.get("CMB_NO_SPT") == "1":  # variant without SPT-3G D1 (comparison with Poulin et al. 2025)
        info["likelihood"].pop("spt")
        for k in ("Tcal", "Ecal"):  # SPT-only calibration nuisances
            info["params"].pop(k)
    return get_model(info)


# ---------- late-time likelihoods ----------
_bao = pd.read_csv(D4 + "bao/desi_gaussian_bao_ALL_GCcomb_mean.txt", sep=r"\s+", comment="#", names=["z", "v", "q"])
_baoCi = np.linalg.inv(np.loadtxt(D4 + "bao/desi_gaussian_bao_ALL_GCcomb_cov.txt"))
_sn = pd.read_csv(D4 + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
_n = int(open(D4 + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
_C = np.loadtxt(D4 + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(_n, _n)
_sel = np.flatnonzero(((_sn.zHD > 0.01) & (_sn.IS_CALIBRATOR == 0)).values)
_sn = _sn.iloc[_sel].reset_index(drop=True)
_snCi = np.linalg.inv(_C[np.ix_(_sel, _sel)])
_one = np.ones(len(_sn))
_F = _one @ _snCi @ _one
MB_LADDER = (-19.253, 0.027)
AGE = (13.57, 0.275)


def chi2_bao(res):
    rd = res.get_derived_params()["rdrag"]
    z = _bao.z.values
    dm = res.comoving_radial_distance(z)
    dh = 299792.458 / res.hubble_parameter(z)
    dv = (z * dm ** 2 * dh) ** (1 / 3)
    pred = np.where(_bao.q == "DM_over_rs", dm, np.where(_bao.q == "DH_over_rs", dh, dv)) / rd
    r = _bao.v.values - pred
    return float(r @ _baoCi @ r)


def chi2_sn(res, ladder):
    dl = (1 + _sn.zHEL.values) * res.comoving_radial_distance(_sn.zHD.values)
    r0 = _sn.m_b_corr.values - 5 * np.log10(dl) - 25
    b = _one @ _snCi @ r0
    c = r0 @ _snCi @ r0
    if ladder:
        m0, s = MB_LADDER
        F = _F + 1 / s ** 2
        bb = b + m0 / s ** 2
        M = bb / F
        return float(c + m0 ** 2 / s ** 2 - bb ** 2 / F), M
    M = b / _F
    return float(c - b ** 2 / _F), M


def run(model_name, ladder, ages, x0=None, maxiter=60, tag=""):
    cmb = build_cmb_model()
    pnames = COSMO + (EDEP if model_name == "ede" else [])
    allp = pnames + [k for k in NUIS if not (os.environ.get("CMB_NO_SPT") == "1" and k in ("Tcal", "Ecal"))]
    base = dict(ombh2=0.02240, omch2=0.1195, theta100=1.04110, logA=3.050, ns=0.968, tau=0.058,
                fede=0.08, log10zc=3.55, thetai=2.7, A_act=1.0, P_act=1.0, Tcal=1.0, Ecal=1.0)
    fix = []
    if x0:
        x0 = dict(x0)
        fix = list(x0.pop("_fix", []))
        base.update(x0)
    fixed_vals = {k: base[k] for k in fix}
    allp = [k for k in allp if k not in fix]  # profile-likelihood support: parameters in _fix are held at x0
    sc = np.array([SCALE[k] for k in allp])
    p0 = np.array([base[k] for k in allp])
    log = open(OUT + f"{model_name}_L{int(ladder)}_A{int(ages)}{tag}.log", "a")
    best = {"f": np.inf}

    def full(p):
        d = dict(zip(allp, p))
        d.update(fixed_vals)
        if model_name == "lcdm":
            d.update(fede=0.0, log10zc=3.5, thetai=2.7)
        if model_name == "ede" and not (0 <= d["fede"] <= 0.3 and 3.0 <= d["log10zc"] <= 4.3 and 0.5 <= d["thetai"] <= 3.05):
            return 1e10, {}
        try:
            lls = cmb.loglikes({**d})[0]
        except Exception as e:  # CAMB failure
            return 1e10, {}
        chi_cmb = -2 * float(np.sum(lls))
        res = ST.res
        dp = res.get_derived_params()
        c_bao = chi2_bao(res)
        c_sn, M = chi2_sn(res, ladder)
        c_tau = ((d["tau"] - 0.0566) / 0.0058) ** 2
        c_cal = ((d["A_act"] - 1) / 0.003) ** 2
        c_age = ((dp["age"] - AGE[0]) / AGE[1]) ** 2
        tot = chi_cmb + c_bao + c_sn + c_tau + c_cal + (c_age if ages else 0.0)
        info = dict(tot=tot, cmb=chi_cmb, **{f"cmb_{n}": -2 * float(l) for n, l in zip(cmb.likelihood.keys(), lls)},
                    bao=c_bao, sn=c_sn, M_B=M, tau_prior=c_tau, cal_prior=c_cal, age_chi2=c_age, H0=ST.H0,
                    age=dp["age"], rdrag=dp["rdrag"], Om=(d["ombh2"] + d["omch2"] + 0.06 / 93.14) / (ST.H0 / 100) ** 2,
                    **d)
        return tot, info

    def f(x):
        tot, info = full(p0 + x * sc)
        if tot < best["f"]:
            best.update(f=tot, info=info)
            log.write(json.dumps({k: (float(v) if isinstance(v, (float, np.floating, int)) else v) for k, v in info.items()}) + "\n")
            log.flush()
        return tot

    lim = dict(fede=(0.0, 0.3), log10zc=(3.0, 4.3), thetai=(0.5, 3.05), tau=(0.01, 0.12))
    bnds = [(((lim[k][0] - base[k]) / SCALE[k]), ((lim[k][1] - base[k]) / SCALE[k])) if k in lim else (None, None)
            for k in allp]
    t = time.time()
    r = minimize(f, np.zeros(len(allp)), method="L-BFGS-B", bounds=bnds,
                 options=dict(eps=0.05, maxiter=maxiter, ftol=1e-8, gtol=1e-4))
    # polish with Powell (robust to finite-difference noise)
    r2 = minimize(f, r.x, method="Powell", bounds=bnds, options=dict(xtol=0.02, ftol=1e-5, maxfev=500))
    out = dict(model=model_name, ladder=ladder, ages=ages, minutes=(time.time() - t) / 60, **best["info"])
    with open(OUT + f"best_{model_name}_L{int(ladder)}_A{int(ages)}{tag}.json", "w") as fh:
        json.dump({k: (float(v) if isinstance(v, (float, np.floating, int, bool)) else v) for k, v in out.items()}, fh, indent=1)
    print(json.dumps({k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in out.items()}))
    return out


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    m, L, A = sys.argv[1], bool(int(sys.argv[2])), bool(int(sys.argv[3]))
    x0 = json.loads(sys.argv[4]) if len(sys.argv) > 4 else None
    run(m, L, A, x0=x0, tag=sys.argv[5] if len(sys.argv) > 5 else "")
