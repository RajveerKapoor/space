"""Attack C kill tests (class W_both). Pre-registration: PREREG.md (commit d67f348).

Every input is a published number (cited inline) or Pantheon+SH0ES data already in the repo.
Run: python3 -I rk-5/attacks/C/c_killtests.py  (from the repo root)
"""
import json, math, os
import numpy as np
from math import log, exp, sqrt
from statistics import NormalDist

N = NormalDist()
def p_from_z(z):           # two-sided
    return math.erfc(abs(z) / sqrt(2))
def z_from_p(p):           # two-sided p -> Gaussian sigma; bisection, accurate in the far tail
    if p >= 1:
        return 0.0
    if p <= 0:
        return float('inf')
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid / sqrt(2)) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
def chi2_sf_even(x, k):    # survival function of chi2 with even dof k
    s, t = 0.0, 1.0
    for i in range(k // 2):
        if i > 0:
            t *= (x / 2) / i
        s += t
    return math.exp(-x / 2) * s
def chi2_1_sf(x):
    return math.erfc(sqrt(x / 2))

out = {}
# ---------------------------------------------------------------- target
dMB, s_dMB = 0.172, 0.033                         # RESULTS.md s1
Q = 0.4 * log(10) * dMB; sQ = 0.4 * log(10) * s_dMB
out['Q'] = [Q, sQ]

# ---------------------------------------------------------------- C2 Gaussian records
def Z_gauss(s, d_obs, sig):
    d_req = Q / s
    return abs(d_req - d_obs) / sqrt(sig**2 + (sQ / s)**2)

recs = {
    # alpha: Oklo (Davis & Hamdan 2015, arXiv:1503.06011) |da/a|<1.3e-8, taken as 1 sigma (conservative)
    'alpha_Oklo':      dict(smax=1e3, obs=0.0, sig=1.3e-8),
    # alpha: ESPRESSO HE0515-4414 z=1.15 (Murphy+2022 A&A 658 A123): (1.3 +- 1.3 +- 0.4) ppm
    'alpha_ESPRESSO':  dict(smax=1e3, obs=1.3e-6, sig=sqrt(1.3**2 + 0.4**2) * 1e-6),
    # alpha: 187Re meteorites (Olive+2004, astro-ph/0309252): (-8 +- 8)e-7
    'alpha_Re187':     dict(smax=1e3, obs=-8e-7, sig=8e-7),
    # mu: methanol z=0.89 (Bagdonaite+2013 PRL 111 231101): (-1.0 +- 0.8 +- 1.0)e-7
    'mu_methanol':     dict(smax=1e3, obs=-1.0e-7, sig=sqrt(0.8**2 + 1.0**2) * 1e-7),
    # X_q: Oklo (Flambaum & Berengut / Flambaum & Wiringa 2009): |dXq/Xq - 0.1 da/a| < 4e-9 (as 1 sigma)
    'Xq_Oklo':         dict(smax=1e3, obs=0.0, sig=4e-9),
}
c2 = {}
for k, r in recs.items():
    zs = [Z_gauss(sg * r['smax'], r['obs'], r['sig']) for sg in (+1, -1)]
    c2[k] = dict(worst_s=r['smax'], Z_worst=min(zs), dlnX_required=Q / r['smax'])
# G_F from 187Re decay rate: dlam/lam = 2 dlnG_F; Olive+2004: dlam/lam = 2e4*(-8+-8)e-7 = -0.016 +- 0.016
gf_obs, gf_sig = -0.016 / 2, 0.016 / 2
gf = {}
for s in (-2.1, -4.0, -1.0, +1.0, +2.1, +4.0):
    gf[str(s)] = Z_gauss(s, gf_obs, gf_sig)
c2['GF_Re187'] = dict(Z_by_s=gf, Z_nominal=gf['-2.1'],
                      Z_worst=min(gf.values()))
out['C2_gaussian'] = c2

# ---------------------------------------------------------------- C2: G and m_p (alpha_G) vs climate
S0, A = 1361.0, 0.30
F_unit = S0 * (1 - A) / 4                        # 238.2 W/m2 absorbed per unit fractional insolation
CO2_down = 30.0      # W/m2: removing ALL CO2 greenhouse (upper bound on downward compensation)
CO2_up = 5.35 * log(5000 / 280)                  # Myhre+1998; 5000 ppm cap > Foster+2017 Phanerozoic max (~3000)
dT_allowed = 25.0    # K; PhanDA GMST envelope 11-36 C (Judd+2024)
ecs_med = sqrt(2.3 * 4.7); ecs_sln = (log(4.7) - log(2.3)) / (2 * 1.645)   # Sherwood+2020 5-95%
def climate_Z(dlnS):
    dF = (exp(dlnS) - 1) * F_unit
    dF_net = max(abs(dF) - (CO2_down if dF > 0 else CO2_up), 0.0)
    if dF_net == 0:
        return dF, 0.0, float('inf'), 0.0
    ecs_need = dT_allowed * 3.7 / dF_net         # ECS that would keep |dT| <= 25 K
    zl = (log(ecs_need) - log(ecs_med)) / ecs_sln  # one-sided lognormal
    # one-sided Gaussian-equivalent sigma of P(ECS <= ecs_need)
    return dF, dF_net, ecs_need, (-zl if zl < 0 else 0.0)

gtab = []
for chan, s_list, orbit_pow in (('G', [1.0, 1.46, 1.5, 2.0], 2.0), ('m_p', [2.0, 2.92, 4.0], None)):
    for s in s_list:
        for sign in (+1, -1):
            for sun_exp in (4.0, 5.6):
                d = Q / (sign * s)                   # dlnX = ln(X_old/X_new)
                if chan == 'G':
                    dlnS = d * (sun_exp + orbit_pow)   # L_sun ∝ G^n, flux ∝ (G M)^2
                    dlnaG = d
                else:
                    dlnaG = 2 * d                       # alpha_G ∝ m_p^2
                    dlnS = dlnaG * sun_exp + 2 * d      # L_sun ∝ alpha_G^n, flux ∝ (G m_p N)^2
                dF, dFn, ecs, Z = climate_Z(dlnS)
                S_eff_old = exp(dlnS) * 0.97           # Gough 1981 standard Sun at ~0.3-0.5 Ga
                gtab.append(dict(chan=chan, s=sign * s, sun_exp=sun_exp, dlnX=d,
                                 S_old_over_S_std=exp(dlnS), S_eff_old=S_eff_old,
                                 dF=dF, dF_net=dFn, ECS_needed=ecs, Z=Z,
                                 runaway=S_eff_old > 1.107))
out['C2_climate'] = gtab
out['C2_climate_minZ'] = {c: min(r['Z'] for r in gtab if r['chan'] == c) for c in ('G', 'm_p')}
# exponent that would evade: |dlnS| allowed with ECS at 5th pct and CO2 cap
ecs5 = 2.3
Fmax_up = dT_allowed * 3.7 / ecs5 + CO2_down
Fmax_dn = dT_allowed * 3.7 / ecs5 + CO2_up
dlnS_max = min(log(1 + Fmax_up / F_unit), -log(1 - Fmax_dn / F_unit))
out['G_evasion'] = dict(dlnS_allowed=dlnS_max, dlnG_allowed=dlnS_max / 7.6,
                        s_needed_to_evade=Q / (dlnS_max / 7.6))

# ---------------------------------------------------------------- SN-only dilemma (C4 / degenerate-only / G_F)
H0_noSN, sH0_noSN = 73.43, 1.80                  # H0DN without SNe (Casertano+26), BREAKTHROUGH.md
H0_true, sH0_true = 68.5, 0.5                     # BAO+BBN (DESI DR2), SOLUTION_SPACE.md
z_noSN = (H0_noSN - H0_true) / sqrt(sH0_noSN**2 + sH0_true**2)
p_noSN = p_from_z(z_noSN)
dil = {}
for lab, dchi2 in (('nominalPV', 6.8), ('doubledPV', 3.7)):  # PLAN.md T1
    pT1 = chi2_1_sf(dchi2)
    X = -2 * (log(pT1) + log(p_noSN))
    pc = chi2_sf_even(X, 4)
    dil[lab] = dict(p_T1=pT1, z_T1=z_from_p(pT1), z_noSN=z_noSN, fisher_X=X, p=pc, Z=z_from_p(pc))
out['SN_only_dilemma'] = dil
# post hoc: G_F record combined with the dilemma (worst-case s)
pg = p_from_z(c2['GF_Re187']['Z_worst'])
for lab in dil:
    X = -2 * (log(pg) + log(dil[lab]['p_T1']) + log(p_noSN))
    dil[lab]['GF_combined_posthoc_Z'] = z_from_p(chi2_sf_even(X, 6))

# ---------------------------------------------------------------- M_Ch width test (Pantheon+)
d = np.genfromtxt('rk-4/data/sn/Pantheon+SH0ES.dat', names=True, dtype=None, encoding=None)
def per_sn(mask):
    cids = np.unique(d['CID'][mask]); x1 = []; m = []; ex = []
    for c in cids:
        r = mask & (d['CID'] == c)
        w = 1 / d['x1ERR'][r]**2
        x1.append(np.sum(w * d['x1'][r]) / np.sum(w)); m.append(d['HOST_LOGMASS'][r][0])
    return np.array(x1), np.array(m)
cal = d['IS_CALIBRATOR'] == 1
hf = (d['zHD'] > 0.023) & (d['zHD'] < 0.15) & ~cal
xc, mc = per_sn(cal); xh, mh = per_sn(hf)
def mean_se(x):
    return x.mean(), x.std(ddof=1) / sqrt(len(x))
# host-mass matched: reweight HF to calibrator log-mass histogram
bins = np.arange(7.0, 12.5, 0.5)
hc, _ = np.histogram(mc, bins); hh, _ = np.histogram(mh, bins)
idx = np.clip(np.digitize(mh, bins) - 1, 0, len(bins) - 2)
w = np.where(hh[idx] > 0, hc[idx] / np.maximum(hh[idx], 1), 0.0)
xw = np.sum(w * xh) / np.sum(w); neff = np.sum(w)**2 / np.sum(w**2)
se_w = sqrt(np.sum(w * (xh - xw)**2) / np.sum(w) / neff)
mC, sC = mean_se(xc); mH, sH = mean_se(xh)
# prediction: M_Ch_old/M_Ch_new = exp(-1.5*dlnG), tau ∝ M^(1/2) at fixed E/M, s ≈ 0.98+0.091 x1 (Guy+2007)
dlnG = Q / 1.46
dlns = 0.5 * (-1.5 * dlnG)
dx1_pred = (exp(dlns) - 1) * 0.98 / 0.091
width = dict(N_cal=len(xc), N_hf=len(xh), x1_cal=[mC, sC], x1_hf=[mH, sH],
             dx1_obs_raw=[mH - mC, sqrt(sH**2 + sC**2)],
             x1_hf_massmatched=[xw, se_w], dx1_obs_massmatched=[xw - mC, sqrt(se_w**2 + sC**2)],
             dx1_pred_G146=dx1_pred)
for k in ('raw', 'massmatched'):
    o, e = width['dx1_obs_' + k]
    width['Z_' + k] = abs(dx1_pred - o) / e
out['width_test'] = width

# width-test Z for a general M_Ch-channel sensitivity s_M = dlnL/dlnM_Ch (mass-matched obs; target error propagated)
o_mm, e_mm = width['dx1_obs_massmatched']
def width_Z(s_M):
    dlnM = Q / s_M
    pred = (exp(0.5 * dlnM) - 1) * 0.98 / 0.091
    epred = abs(0.5 * dlnM * sQ / Q) * 0.98 / 0.091
    return pred, abs(pred - o_mm) / sqrt(e_mm**2 + epred**2)
out['width_Z_vs_sM'] = {f'{sM:+.2f}': width_Z(sM) for sM in (-2.0, -1.5, -0.973, -0.5, 0.5, 0.973, 1.0, 1.5, 2.0)}
# per-corner combination for G and m_p: climate (Sun) and width (SN light curves) are independent data
for r in gtab:
    sM = r['s'] / (-1.5) if r['chan'] == 'G' else r['s'] / (-2.0)
    pred, zw = width_Z(sM)
    pc = p_from_z(r['Z']); pw = p_from_z(zw)
    r['s_MCh'] = sM; r['dx1_pred'] = pred; r['Z_width'] = zw
    r['Z_combined'] = z_from_p(chi2_sf_even(-2 * (log(max(pc, 1e-300)) + log(max(pw, 1e-300))), 4))
out['C2_G_mp_minZ_combined'] = {c: min(r['Z_combined'] for r in gtab if r['chan'] == c) for c in ('G', 'm_p')}
out['C2_G_mp_minZ_climate_only'] = out['C2_climate_minZ']

os.makedirs('rk-5/attacks/C', exist_ok=True)
with open('rk-5/attacks/C/c_killtests_out.json', 'w') as f:
    json.dump(out, f, indent=1, default=float)

# ---------------------------------------------------------------- print summary
print(f"Q = {Q:.4f} +- {sQ:.4f}")
for k, v in c2.items():
    print(f"C2 {k:15s} Z_worst = {v['Z_worst']:.3g}")
print("G_F by s:", {k: round(v, 2) for k, v in gf.items()})
print("climate min Z:", out['C2_climate_minZ'])
for r in gtab:
    print(f"  {r['chan']:3s} s={r['s']:+.2f} n_sun={r['sun_exp']} dlnX={r['dlnX']:+.4f} S_old/S={r['S_old_over_S_std']:.3f}"
          f" dF={r['dF']:+.0f} net={r['dF_net']:.0f} ECSneed={r['ECS_needed']:.2f} Z={r['Z']:.1f} runaway={r['runaway']}")
print("G evasion:", out['G_evasion'])
print("SN-only dilemma:", json.dumps(dil, indent=1))
print("width:", json.dumps(width, indent=1, default=float))
print("width Z vs s_M:", {k: (round(v[0], 3), round(v[1], 2)) for k, v in out['width_Z_vs_sM'].items()})
for r in gtab:
    print(f"  {r['chan']:3s} s={r['s']:+.2f} n={r['sun_exp']} Zclim={r['Z']:.1f} dx1pred={r['dx1_pred']:+.2f} Zwidth={r['Z_width']:.1f} Zcomb={r['Z_combined']:.1f}")
print("min combined:", out['C2_G_mp_minZ_combined'])
