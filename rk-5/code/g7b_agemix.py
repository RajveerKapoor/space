"""G7b redone: progenitor-age mix of calibrators vs Hubble-flow SNe from the SALT2 stretch distribution, via a
two-mode mixture likelihood (referee REVIEW_1, fix 2). This test is post hoc and depends on the model.

Model (Nicolas et al. 2021, A&A 649, A74; arXiv:2005.09441, Eq. 2-3, Table 2; checked against the arXiv v2 PDF):
  young SNe (log LsSFR >= -10.82):  x1 ~ N(mu1, s1^2)
  old SNe:                          x1 ~ a N(mu1, s1^2) + (1-a) N(mu2, s2^2)
  Fiducial row: mu1 = 0.37+-0.05, s1 = 0.61+-0.04, mu2 = -1.22+-0.16, s2 = 0.56+-0.10, a = 0.51+-0.09
                (old-mode mean a mu1 + (1-a) mu2 = -0.41).
  SNfactory-only and Conservative rows are used as model-choice variants.
For a sample with young fraction f, each SN has the likelihood (measurement error dx1 added in quadrature)
  p_i(f) = f N1_i + (1-f) [a N1_i + (1-a) N2_i] = A_i + f B_i.
This is concave in f, and we fit it by maximum likelihood with f restricted to [0, 1]. The mixture uses the whole x1
distribution. The mean-x1 mapping f = (<x1> - m_old)/(mu1 - m_old) used in rk-5 v1 is also shown for comparison: it
discards the shape, and only the low-x1 mode is unique to old SNe.

Uncertainties: N_MC draws, each resampling the SNe in every sample with replacement (bootstrap) and drawing the
Table-2 parameters as independent Gaussians (the paper gives no covariances; s>0 and 0<a<1 enforced).
Profile-likelihood 68% intervals at the fiducial parameters are reported as well.

Implied magnitude offset: Delta M_age = gamma * (f_cal - f_HF), with gamma = M(young) - M(old) > 0 (young fainter).
A positive value makes calibrators fainter, which is the sign that reduces the H0 tension. Steps used:
  Rigault+20 (arXiv:1806.03849 abstract): 0.163 +- 0.029 (LsSFR step alone);
                                          0.129 +- 0.032 (fitted simultaneously with a mass step; m_b_corr already
                                          contains a mass step, so this is the more relevant one);
  illustrative smaller steps 0.10 and 0.05 (no error).
CAVEATS: (1) The step is measured AFTER x1 (and c) standardisation, so it is an extra magnitude offset at fixed x1;
x1 only tells us the age mix through the population model. (2) Pantheon+ m_b_corr already includes a host-mass step
and BS21 bias corrections, which absorb part of any age effect. (3) Pantheon+ x1 (SALT2 retrained, Brout+22) is not
identical to the SALT2.4 x1 used by Nicolas+21. (4) The Hubble-flow samples are magnitude-limited and partly
galaxy-targeted, so their x1 distribution is affected by selection (Malmquist bias favours high x1 at higher z).
(5) The answer depends on WHICH Hubble-flow sample is relevant, so several are reported:
    all Pantheon+ HF at 0.023 < z < 0.15 (the referee's comparison);
    the SH0ES HF sample (USED_IN_SH0ES_HF; sets the SH0ES ladder intercept);
    all HF at z > 0.023;
    HF at z > 0.295. BAO starts at z = 0.295, so with a free-form H(z) these SNe fix the inverse-ladder M_IDL
    that enters Delta M = M_cal - M_IDL. Its x1-based f is an upper estimate because of Malmquist selection.
Selection variants: none, and |x1| < 2 for every sample (the SH0ES HF cut) with the mixture renormalised over
the window.

Run from rk-5/code:  python g7b_agemix.py  -> results/g7b_agemix_fits.csv, g7b_agemix_dM.csv, g7b_agemix.json
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import numpy as np, pandas as pd
from scipy.stats import norm, kstest

OUT = "/home/user/space/rk-5/results/"
DAT = "/home/user/space/rk-4/data/sn/Pantheon+SH0ES.dat"
N_MC = 2000
rng = np.random.default_rng(2021)

# Nicolas+21 Table 2: (value, error) for mu1, s1, mu2, s2, a
TABLE2 = {
    "Fiducial": dict(mu1=(0.37, 0.05), s1=(0.61, 0.04), mu2=(-1.22, 0.16), s2=(0.56, 0.10), a=(0.51, 0.09)),
    "SNfactory": dict(mu1=(0.41, 0.08), s1=(0.55, 0.06), mu2=(-1.38, 0.10), s2=(0.44, 0.08), a=(0.48, 0.08)),
    "Conservative": dict(mu1=(0.38, 0.05), s1=(0.60, 0.04), mu2=(-1.26, 0.13), s2=(0.53, 0.08), a=(0.47, 0.09)),
}
STEPS = {"Rigault20 LsSFR 0.163": (0.163, 0.029), "Rigault20 LsSFR|mass 0.129": (0.129, 0.032),
         "illustrative 0.10": (0.10, 0.0), "illustrative 0.05": (0.05, 0.0)}


def delta_z(z, K=0.87):
    """Nicolas+21 / Rigault+20 Eq. 1: expected young fraction vs redshift."""
    return 1 / (1 / K * (1 + z) ** -2.8 + 1)


def per_sn(df, how):
    """Collapse duplicate light curves of one SN (Pantheon+ lists one row per survey). Returns x1, dx1, z, weight."""
    df = df.assign(key=df.CID.astype(str).str.replace("_ANU", "", regex=False))
    if how == "rows":  # every row, weighted 1/n_dup, so each SN counts once
        n = df.groupby("key").x1.transform("size").values
        return df.x1.values, df.x1ERR.values, df.zHD.values, 1.0 / n
    if how == "best":
        b = df.loc[df.groupby("key").x1ERR.idxmin()]
        return b.x1.values, b.x1ERR.values, b.zHD.values, np.ones(len(b))
    w = 1 / df.x1ERR ** 2
    g = df.assign(w=w, wx=w * df.x1).groupby("key").agg(w=("w", "sum"), wx=("wx", "sum"), z=("zHD", "mean"))
    return (g.wx / g.w).values, (1 / np.sqrt(g.w)).values, g.z.values, np.ones(len(g))


def comps(x, dx, p, cut=None):
    """Per-SN likelihood p_i(f) = A_i + f B_i. With cut = X, the sample is restricted to |x1| < X, and each mode
    is renormalised over the window (observed x1, so the per-SN error is included). f is then the young fraction
    AFTER the cut, which is the fraction that matters for the sample's mean magnitude."""
    S1 = np.sqrt(p["s1"] ** 2 + dx ** 2)
    S2 = np.sqrt(p["s2"] ** 2 + dx ** 2)
    N1 = norm.pdf(x, p["mu1"], S1)
    N2 = norm.pdf(x, p["mu2"], S2)
    if cut is None:
        A = p["a"] * N1 + (1 - p["a"]) * N2
        B = (1 - p["a"]) * (N1 - N2)
        return A, B
    Z1 = norm.cdf(cut, p["mu1"], S1) - norm.cdf(-cut, p["mu1"], S1)
    Z2 = norm.cdf(cut, p["mu2"], S2) - norm.cdf(-cut, p["mu2"], S2)
    Y = N1 / Z1
    O = (p["a"] * N1 + (1 - p["a"]) * N2) / (p["a"] * Z1 + (1 - p["a"]) * Z2)
    return O, Y - O


def fit_f(A, B, w):
    """ML f in [0,1] for sum w log(A + f B) (concave). Bisection on the derivative."""
    def g(f):
        return np.sum(w * B / (A + f * B))
    if g(0.0) <= 0:
        return 0.0
    if g(1.0) >= 0:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def loglike(f, A, B, w):
    return np.sum(w * np.log(A + f * B))


def profile_interval(A, B, w, fhat):
    L0 = loglike(fhat, A, B, w)

    def edge(a, b):  # find f between a (inside) and b (outside) where 2 dlnL = 1
        if 2 * (L0 - loglike(b, A, B, w)) < 1:
            return b
        for _ in range(60):
            m = 0.5 * (a + b)
            if 2 * (L0 - loglike(m, A, B, w)) < 1:
                a = m
            else:
                b = m
        return 0.5 * (a + b)
    return edge(fhat, 0.0), edge(fhat, 1.0)


def fisher_err(A, B, w, f):
    return 1 / np.sqrt(np.sum(w * B ** 2 / (A + f * B) ** 2))


def mixture_ks(x, dx, p, f):
    """KS test of the per-SN fitted mixture (errors convolved): PIT values should be U(0,1)."""
    s1 = np.sqrt(p["s1"] ** 2 + dx ** 2)
    s2 = np.sqrt(p["s2"] ** 2 + dx ** 2)
    w1 = f + (1 - f) * p["a"]
    u = w1 * norm.cdf(x, p["mu1"], s1) + (1 - w1) * norm.cdf(x, p["mu2"], s2)
    return kstest(u, "uniform").pvalue


def draw_params(row):
    while True:
        p = {k: rng.normal(v, e) for k, (v, e) in row.items()}
        if p["s1"] > 0.05 and p["s2"] > 0.05 and 0 < p["a"] < 1:
            return p


def mc(data, names, cut, n, with_boot=True, with_params=True):
    F = np.empty((n, len(names)))
    p0 = {k: v[0] for k, v in TABLE2["Fiducial"].items()}
    for it in range(n):
        p = draw_params(TABLE2["Fiducial"]) if with_params else p0
        for j, s in enumerate(names):
            x, dx, z, w = data[s]
            k = rng.integers(0, len(x), len(x)) if with_boot else np.arange(len(x))
            A, B = comps(x[k], dx[k], p, cut)
            F[it, j] = fit_f(A, B, w[k])
    return F


def main():
    d = pd.read_csv(DAT, sep=r"\s+")
    hf = d[(d.IS_CALIBRATOR == 0) & (d.zHD > 0.023)]
    samples = {
        "calibrators": d[d.IS_CALIBRATOR == 1],
        "HF 0.023<z<0.15": hf[hf.zHD < 0.15],
        "SH0ES HF (USED_IN_SH0ES_HF)": d[d.USED_IN_SH0ES_HF == 1],
        "HF all z>0.023": hf,
        "HF z>0.295 (BAO overlap; sets M_IDL)": hf[hf.zHD > 0.295],
    }
    selections = {"none": None, "|x1|<2 truncated": 2.0}
    fits, mc_out = [], []
    for selname, cut in selections.items():
        for how in ("mean", "best", "rows"):
            data = {k: per_sn(v if cut is None else v[v.x1.abs() < cut], how) for k, v in samples.items()}
            for prow, pr in TABLE2.items():
                p = {k: v[0] for k, v in pr.items()}
                mold = p["a"] * p["mu1"] + (1 - p["a"]) * p["mu2"]
                for sname, (x, dx, z, w) in data.items():
                    A, B = comps(x, dx, p, cut)
                    fh = fit_f(A, B, w)
                    lo, hi = profile_interval(A, B, w, fh)
                    xbar = np.sum(w * x) / np.sum(w)
                    fits.append(dict(selection=selname, dedup=how, params=prow, sample=sname, n_SN=int(round(w.sum())),
                                     mean_x1=xbar, sd_x1=np.sqrt(np.sum(w * (x - xbar) ** 2) / np.sum(w)),
                                     frac_x1_lt_m1=float(np.sum(w * (x < -1)) / np.sum(w)),
                                     f_young=fh, f_lo68=lo, f_hi68=hi, f_fisher_err=fisher_err(A, B, w, fh),
                                     f_meanx1_mapping=(xbar - mold) / (p["mu1"] - mold), old_mode_mean=mold,
                                     delta_z_expected=float(np.sum(w * delta_z(z)) / np.sum(w)),
                                     ks_p_mixture=mixture_ks(x, dx, p, fh) if cut is None else np.nan))
            if how != "mean":
                continue
            # Monte Carlo (dedup = mean): bootstrap SNe + Table-2 parameter draws; plus parameter-only spread
            names = list(data)
            F = mc(data, names, cut, N_MC)
            Fp = mc(data, names, cut, 400, with_boot=False)
            for j, s in enumerate(names):
                mc_out.append(dict(selection=selname, quantity="f_young", sample=s, median=np.median(F[:, j]), mean=F[:, j].mean(),
                                   sd=F[:, j].std(), p16=np.percentile(F[:, j], 16), p84=np.percentile(F[:, j], 84),
                                   sd_params_only=Fp[:, j].std()))
            for j, s in enumerate(names[1:], start=1):
                df_ = F[:, 0] - F[:, j]
                dfp = Fp[:, 0] - Fp[:, j]
                mc_out.append(dict(selection=selname, quantity="Delta_f = f_cal - f_HF", sample=s, median=np.median(df_),
                                   mean=df_.mean(), sd=df_.std(), p16=np.percentile(df_, 16), p84=np.percentile(df_, 84),
                                   sd_params_only=dfp.std(), P_le_0=float(np.mean(df_ <= 0))))
                for st, (g, eg) in STEPS.items():
                    dm = (g + eg * rng.standard_normal(N_MC)) * df_
                    mc_out.append(dict(selection=selname, quantity=f"Delta_M_age [{st}]", sample=s, median=np.median(dm),
                                       mean=dm.mean(), sd=dm.std(), p16=np.percentile(dm, 16), p84=np.percentile(dm, 84),
                                       sd_params_only=(g * dfp).std(), P_le_0=float(np.mean(dm <= 0))))
    fdf = pd.DataFrame(fits)
    mdf = pd.DataFrame(mc_out)
    pd.set_option("display.width", 280)
    pd.set_option("display.max_rows", 500)
    pd.set_option("display.max_colwidth", 40)
    print(fdf[(fdf.dedup == "mean")].round(3).to_string(index=False))
    print(fdf[(fdf.dedup != "mean") & (fdf.params == "Fiducial")][["selection", "dedup", "sample", "n_SN", "f_young", "f_lo68", "f_hi68"]].round(3).to_string(index=False))
    print(mdf.round(4).to_string(index=False))
    fdf.to_csv(OUT + "g7b_agemix_fits.csv", index=False)
    mdf.to_csv(OUT + "g7b_agemix_dM.csv", index=False)
    with open(OUT + "g7b_agemix.json", "w") as f:
        json.dump(dict(model="Nicolas+21 Table 2 two-mode stretch mixture; ML young fraction in [0,1]; "
                             "MC = bootstrap SNe + independent Table-2 (fiducial) parameter draws; dedup = per-SN weighted mean x1",
                       N_MC=N_MC, steps=STEPS, mc=mdf.to_dict(orient="records"),
                       caveats=["age step measured after x1/c standardisation (offset at fixed x1)",
                                "m_b_corr already contains a mass step and BS21 bias corrections",
                                "Pantheon+ SALT2 x1 is not identical to the SALT2.4 x1 of Nicolas+21",
                                "HF samples are selection-affected (Malmquist favours high x1 at high z; low-z partly galaxy-targeted)",
                                "Table-2 parameter covariances are not published: drawn independently",
                                "Which HF sample is relevant matters: SH0ES H0 uses the SH0ES HF sample; the inverse-ladder M_IDL is set by z>~0.3 SNe"]),
                  f, indent=1, default=float)


if __name__ == "__main__":
    main()
