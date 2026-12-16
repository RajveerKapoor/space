"""Challenger-2 computations (rk-5, 2026-12-16).

Everything here is arithmetic on published / project numbers; no likelihood is re-fitted.
Sections:
  A. Two-world likelihood ratio for the ladder-free absolute scale (all selections in REVIEW_U2).
  B. Best case and required precision: what sigma would a ladder-free H0 need to decide at >=4 sigma.
  C. The clock arm alone: required total age error.
  D. Transfer-standard consistency test (TSCT): c x t distances vs ladder distances in the same galaxy.
  E. Lensed SN Ia absolute magnitude (F * dt^2): number of systems needed.
  F. Hidden common modes: maximal size each can reach on Delta M_B and on O1/O2.
Run:  python -I -B ceiling.py  > ceiling.out
"""
import math
from scipy.stats import norm
from scipy.optimize import brentq

def sig_equiv_lr(lnB):
    """Gaussian-equivalent significance of a likelihood ratio between two simple hypotheses."""
    return math.copysign(math.sqrt(2 * abs(lnB)), lnB)

def lnL_gauss(m, sm, mu, sp):
    v = sm**2 + sp**2
    return -0.5 * (m - mu)**2 / v - 0.5 * math.log(2 * math.pi * v)

# ---------------------------------------------------------------- inputs
# World (i): standard early universe, distance network biased. H0_true from r_d = 147.09 physics.
W1 = {"(i) BAO+BBN DESI DR2 68.5+-0.5": (68.5, 0.5),
      "(i) inverse ladder free-form 67.4+-1.0": (73.18 * 10**(-0.172 / 5), 73.18 * 10**(-0.172 / 5) * 0.033 * math.log(10) / 5),
      "(i) CMB-SPA LCDM 67.19+-0.38": (67.19, 0.38)}
# World (ii): ladder right, new physics; H0_true = distance network.
W2 = {"(ii) O1+O2 73.18+-0.82": (73.18, 0.82), "(ii) H0DN 73.50+-0.81": (73.50, 0.81)}
# Ladder-free selections (REVIEW_U2 Sec. 1.3 and PLAN.md REVIEW_U2 item 4/5), H0, sigma
SEL = [("CMB-friendly (review)", 68.37, 1.07),
       ("no masers (overlap with O2 removed)", 69.06, 1.22),
       ("baseline v2 (A_eff)", 69.28, 1.17),
       ("both single-object EPMs out", 69.54, 1.23),
       ("neutral-b, no SN II", 69.57, 1.11),
       ("symmetric, both EPMs in, sys=stat", 70.31, 1.11),
       ("neutral-b", 70.34, 1.04),
       ("neutral (KN with 250 km/s)", 70.55, 1.07),
       ("LF6 moderate ladder-friendly", 71.02, 1.09),
       ("LF3 ladder-friendly", 72.58, 1.12)]

print("=" * 100)
print("A. Two-world likelihood ratio, ladder-free absolute scale (positive = favours world (i))")
print("=" * 100)
for k1, (m1, s1) in W1.items():
    for k2, (m2, s2) in W2.items():
        print(f"\n{k1}  vs  {k2}")
        print(f"  {'selection':40s} {'H0':>6s} {'sig':>5s} {'pull(i)':>8s} {'pull(ii)':>8s} {'lnB(i:ii)':>9s} {'sigma-eq':>8s}")
        for name, m, sm in SEL:
            l1 = lnL_gauss(m, sm, m1, s1); l2 = lnL_gauss(m, sm, m2, s2)
            p1 = (m - m1) / math.hypot(sm, s1); p2 = (m - m2) / math.hypot(sm, s2)
            print(f"  {name:40s} {m:6.2f} {sm:5.2f} {p1:+8.2f} {p2:+8.2f} {l1-l2:+9.2f} {sig_equiv_lr(l1-l2):+8.2f}")

print("\n" + "=" * 100)
print("B. Best case for the present precision, and the precision needed for a 4-sigma decision")
print("=" * 100)
m1, s1 = W1["(i) BAO+BBN DESI DR2 68.5+-0.5"]; m2, s2 = W2["(ii) O1+O2 73.18+-0.82"]
for sm in (1.2, 1.1, 1.0, 0.8, 0.6, 0.4, 0.2, 0.0):
    # truth = world (i): measurement lands on m1; separation measured against world (ii)
    zi = (m2 - m1) / math.hypot(sm, s2); zii = (m2 - m1) / math.hypot(sm, s1)
    mid = 0.5 * (m1 + m2)
    zmid1 = (mid - m1) / math.hypot(sm, s1); zmid2 = (m2 - mid) / math.hypot(sm, s2)
    print(f"  sigma_lf={sm:4.2f}: lands on (i) -> (ii) rejected at {zi:4.2f}; lands on (ii) -> (i) rejected at {zii:4.2f};"
          f" lands midway ({mid:.2f}) -> (i) at {zmid1:4.2f}, (ii) at {zmid2:4.2f}")
for label, target in (("truth=(i)", "i"), ("truth=(ii)", "ii")):
    f = (lambda sm: (m2 - m1) / math.hypot(sm, s2) - 4) if target == "i" else (lambda sm: (m2 - m1) / math.hypot(sm, s1) - 4)
    try:
        print(f"  {label}: sigma_lf needed for a 4-sigma rejection of the other world = {brentq(f, 0, 5):.2f} km/s/Mpc")
    except ValueError:
        print(f"  {label}: 4 sigma unreachable")
# observed central value fixed at the neutral 70.3: can either world be rejected at 4 sigma for any sigma_lf?
for m in (69.3, 70.3):
    print(f"  if the ladder-free value stays at {m}: max rejection (sigma_lf -> 0) of (i) = {(m-m1)/s1:.2f}, of (ii) = {(m2-m)/s2:.2f}")

print("\n" + "=" * 100)
print("C. Clock arm: t0 predictions and the age precision needed")
print("=" * 100)
A, sA = 0.959, 0.009
K = 977.792  # Gyr * km/s/Mpc
t_ii = A * K / 73.50; st_ii = t_ii * math.hypot(sA / A, 0.81 / 73.50)
t_i = A * K / 68.5; st_i = t_i * math.hypot(sA / A, 0.5 / 68.5)
print(f"  world (ii) t0 = {t_ii:.2f} +- {st_ii:.2f} Gyr ; world (i) t0 = {t_i:.2f} +- {st_i:.2f} Gyr ; difference {t_i-t_ii:.2f} Gyr")
T = 13.74
for sT, lab in ((0.37, "MSTO A+B, quadrature"), (0.52, "MSTO A+B, linear (Z=1.9)"), (0.65, "error scale x1.8 (GC-III vs VandenBerg)")):
    zii = (T - t_ii) / math.hypot(sT, st_ii); zi = (T - t_i) / math.hypot(sT, st_i)
    Li = norm.cdf(-zi); Lii = norm.cdf(-zii)  # one-sided: P(true t0 >= object age)
    print(f"  T={T} +- {sT} ({lab}): Z(ii)={zii:.2f}, Z(i)={zi:+.2f}, one-sided LR(i:ii)={Li/Lii:6.1f} -> {sig_equiv_lr(math.log(Li/Lii)):.2f} sigma-eq")
need = math.sqrt(max(((T - t_ii) / 4)**2 - st_ii**2, 0))
print(f"  4-sigma rejection of (ii) with T fixed at 13.74 needs total clock error <= {need:.2f} Gyr ({100*need/T:.1f}%)")

print("\n" + "=" * 100)
print("D. Transfer-standard consistency test (same galaxy: c x t distance / ladder distance)")
print("=" * 100)
# (galaxy, c x t method, D_cxt, err, ladder method, D_lad, err)
rows = [
    ("NGC 4993", "kilonova EPM (Sneppen+23, stat)", 44.5, 0.8, "SBF (Cantiello+18)", 40.7, 2.4),
    ("M81", "SN 1993J VLBI ESM (Bartel+07)", 3.96, math.hypot(0.05, 0.29), "Ceph 3.60/TRGB 3.73-3.85 (adopt 3.73)", 3.73, 0.12),
    ("NGC 4151", "dust parallax (Honig+14)", 19.0, 2.5, "Cepheid (Yuan+20)", 15.8, 0.4),
    ("M51", "SN 2005cs tailored EPM", 7.34, 0.39, "Cepheid (Csornyei+23)", 7.59, 0.30),
    ("NGC 1637", "SN 1999em tailored EPM", 11.4, 0.95, "Cepheid/JAGB (adopt JAGB 11.38)", 11.38, 0.58),
    ("NGC 6946", "SN 2004et+2017eaw tailored EPM", 6.26, 0.23, "TRGB (Anand+18 7.72 / EDD 6.95; adopt mean 7.34+-0.39)", 7.34, 0.39),
]
def ratio(r, extra_lad=0.0, extra_cxt=0.0):
    g, mth, d1, e1, lm, d2, e2 = r
    R = d1 / d2
    e = R * math.sqrt((e1 / d1)**2 + extra_cxt**2 + (e2 / d2)**2 + extra_lad**2)
    return R, e
def wmean(vals):
    w = [1 / e**2 for _, e in vals]; m = sum(v * wi for (v, _), wi in zip(vals, w)) / sum(w)
    chi2 = sum((v - m)**2 / e**2 for v, e in vals)
    return m, 1 / math.sqrt(sum(w)), chi2, len(vals) - 1
R1, R2 = 73.18 / 68.5, 1.0
print(f"  predictions: world (i) R = H0_ladder/H0_true = {R1:.3f} (range {73.18/67.4:.3f}-{73.18/68.5:.3f}); world (ii) R = 1.000")
for extra in (0.0, 0.03):
    print(f"\n  per-galaxy ladder heterogeneity term added in quadrature: {extra:.2f}; c x t single-object systematic 0.05 on KN/ESM/dust")
    vals = []
    for r in rows:
        ex_c = 0.05 if r[0] in ("NGC 4993", "M81", "NGC 4151") else 0.0
        R, e = ratio(r, extra_lad=extra, extra_cxt=ex_c)
        vals.append((r[0], R, e))
        print(f"    {r[0]:9s} {r[1]:34s} R = {R:.3f} +- {e:.3f}")
    sets = {"non-SN-II c x t (KN, ESM, dust)": ["NGC 4993", "M81", "NGC 4151"],
            "SN II tailored EPM (M51, N1637, N6946)": ["M51", "NGC 1637", "NGC 6946"],
            "all six": [v[0] for v in vals]}
    res = {}
    for k, gl in sets.items():
        m, e, c2, dof = wmean([(R, e) for g, R, e in vals if g in gl])
        res[k] = (m, e)
        print(f"    {k:40s} <R> = {m:.3f} +- {e:.3f}  chi2={c2:.2f}/{dof}  vs (ii): {(m-1)/e:+.2f} sig  vs (i): {(m-R1)/e:+.2f} sig")
    (a, ea), (b, eb) = res["non-SN-II c x t (KN, ESM, dust)"], res["SN II tailored EPM (M51, N1637, N6946)"]
    print(f"    internal consistency of the c x t family (non-SN-II vs SN-II EPM): {(a-b)/math.hypot(ea,eb):.2f} sigma")
print("  NOTE: M51 ladder itself: Cepheid 7.59 vs TRGB 8.58 (13%); NGC 6946 TRGB 7.72 vs 6.95 (11%):"
      " the ladder distances of these non-calibrator galaxies are heterogeneous at ~10%.")
sig_needed = (R1 - 1) / 4
print(f"  4-sigma separation of R=1 from R={R1:.3f} needs sigma(<R>) <= {sig_needed:.3f}; with 5% per galaxy that is N >= {math.ceil((0.05/sig_needed)**2)} galaxies")

print("\n" + "=" * 100)
print("E. Lensed SN Ia absolute magnitude from F * dt^2 (H0-free, mass-sheet-free)")
print("=" * 100)
dM = 0.172
for sper in (0.15, 0.25, 0.35):
    n = math.ceil((sper / (dM / 4))**2)
    print(f"  per-system sigma(M_B) = {sper:.2f} mag -> N >= {n} systems for a 4-sigma separation of -19.425 vs -19.253")
print("  usable now (time delay >> error, SN Ia): SN H0pe, SN Encore -> sigma(M_B) ~ 0.2-0.3 combined -> <= 1 sigma")

print("\n" + "=" * 100)
print("F. Hidden common modes: maximal effect (see CHALLENGE.md table for sources)")
print("=" * 100)
# 1. any effect confined to redshifts/velocities of Hubble-flow galaxies: K2 shows Delta M_B constant 0.172-0.181 for z_min 0.023-0.40
print("  Redshift frame / CMB dipole / flow model / Malmquist / lumpy-H0: enter only via redshifts; Delta M_B is built from"
      " calibrator geometric distances and BAO, K2 shows it constant for z_min=0.023..0.40 -> effect on Delta M_B: 0")
# 2. local outflow below z=0.023 bounded by T1's non-calibrator step 0.04+-0.03 mag
lo = 10**((0.04 + 2 * 0.03) / 5) - 1
print(f"  Local expansion excess below z=0.023 (affects O2 SBF/masers only): T1 Delta_nc=0.04+-0.03 mag -> <= {100*lo:.1f}% (2 sigma)")
# 3. MCP velocity-treatment spread
print(f"  MCP maser velocity-model spread 71.8-76.9 (Pesce+20) -> +-3.4% on the maser part of O2 (weight <= 40%) -> <= 1.4% on O2")
# 4. d_L vs d_A for anchors/hosts
print(f"  d_L vs d_A confusion at z<=0.0015 (NGC 4258) -> <= {100*((1.0015)**2-1):.2f}%")
# 5. gravitational redshift of group galaxies
print(f"  Gravitational redshift +10..20 km/s at cz=5000 km/s -> <= {100*20/5000:.1f}%")
# 6. Gaia zp common to MW anchor and GC clocks
for plx in (300, 1000):
    print(f"  Gaia parallax zp error 5 uas on a {plx} uas MW Cepheid -> {100*5/plx:.1f}% (and R22 fits the zp: absorbed)")
print("  DR4 GC parallaxes: 9 uas per cluster, DR4-DR3 offset consistent with 0 (2612.03531); NGC 6397 (416 uas): 2.2% -> ~0.4 Gyr")
