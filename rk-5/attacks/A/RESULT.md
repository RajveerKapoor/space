# Attack A result: "the local distance ladder is wrong" (class 𝒲_L)

Written 2026-12-16, 12:33 UTC. Pre-registration: PREREG.md (commit 7ff63ee), committed before any statistic below
was computed. Code: p2_samescale.py → p2_samescale.json (+ p2_d2_rows.csv); split_mech.py → split_mech.json.
Data:
- li25_table3_raw.csv: Li, Riess+25, arXiv:2504.08921, Table 3, parsed from the arXiv source;
- Pantheon+SH0ES with the released STAT+SYS covariance;
- the SBF moduli and SN–host list of code/t3_sbf.py (Jensen+21, Garnavich+23), moved to the Jensen+25 zero point.

## Verdict

**𝒲_L is not killed and not supported. Both sub-worlds are disfavoured at about 3.3σ, each by a different test. No
ladder-side mechanism was found.**

| Sub-world | Strongest test | Significance against it | New here? |
|---|---|---|---|
| P1 (host stellar distances 7% short) | NGC 4258 host-like transfer, −0.028 ± 0.043 | 3.3σ | no (existing) |
| P1, informational combination | + SN 1987A full-spectrum EPM (P1 needs EPM 14% short; Q = 0.99 ± 0.055) | 3.7σ (Fisher, 2 tests) | combination only |
| P2 (calibrator SNe Ia 0.172 mag off, distances right) | same-scale calibrator vs non-calibrator SNe Ia (D1 + D2) | **3.31σ** (3.03σ with fitted σ_extra) | **yes** |
| P2, informational combination | + non-SN-II c×t R (1.5σ) + SN 1987A (EPM 8% short, 1.3σ) | 3.1σ (Fisher, 3 tests); Stouffer 3.5σ | combination only |
| P2-vol (every SN within the calibrator volume) | blind SBF hosts at D > 40 Mpc, absolute zero point | 3.38σ | yes |

The pre-registered class kill needs both sub-worlds at ≥ 4σ. It is **not reached**. As the PREREG §4 power gate said
in advance, it **cannot** be reached for P1 with public data: no non-SN, non-N4258 absolute distance at host-like
distance reaches even 1σ power.

## 1. P2 kill test: same-scale calibrator vs non-calibrator SNe Ia (new)

**Construction.** Put R22-calibrator SNe Ia and other SNe Ia on one stellar distance scale, the N4258-anchored TRGB
scale, and compare their standardized M_B.
- The anchor, the TRGB zero point, any P1-type transfer bias and the BAO/Hubble-flow tie all cancel exactly.
- What survives is the P2 statement itself: SNe Ia outside the SH0ES calibrator set should be flow-like, i.e.
  0.172 mag **brighter**.
- Prediction for Δ = ⟨M_B⟩(non-calibrator) − ⟨M_B⟩(R22 calibrators): −0.172 under P2; 0 under the ladder-right world
  and under P1.

| Dataset | N | Δ | z_P2 | z_0 |
|---|---|---|---|---|
| D1: Li+25 TRGB hosts, 20 R22 vs 15 non-R22 SNe (**not blind**; see PREREG §0) | 35 SNe | −0.068 ± 0.044 | 2.33 | −1.54 |
| D1 with σ_extra = 0.081 (χ²/dof 43.9/33 → 1) | | −0.065 ± 0.054 | 1.98 | −1.20 |
| D2: SBF hosts, Fornax removed, Jensen+25 TRGB zero point, σ_cal = 0.048 (**blind**) | 28 rows, 20 hosts | +0.091 ± 0.075 | 3.50 | +1.21 |
| D2 at D_SBF > 40 Mpc only (P2-vol) | 21 rows | +0.092 ± 0.078 | 3.38 | +1.18 |
| **Combined (joint GLS, shared calibrator mean)** | | **−0.035 ± 0.041** | **3.31** | −0.85 |
| Combined with σ_extra in both | | −0.023 ± 0.049 | 3.03 | −0.47 |

Sensitivities (pre-registered, not used for the verdict):

| Variant | z_P2 |
|---|---|
| D1 without NGC 1316 | 3.10 |
| D1 with A22/EDD TRGB | 3.24 |
| D1 split by host instead of by SN | 2.43 |
| D2 without the 0.04 per-galaxy recalibration term | 3.54 |
| D2 on the Cepheid SBF scale vs R22 Cepheid μ | 2.40 (σ_cal 0.09) |

**Reading.**
- The blind SBF-host SNe come out at M_B = −19.18 on the TRGB scale. They are *fainter* than the calibrators, not
  0.17 brighter.
- D1 sits between the two predictions, nearer the null. Its "non-calibrator" pull comes mostly from NGC 1316's three
  SNe; without that host, D1 alone gives z_P2 = 3.1.
- D1 and D2 differ by about 1.8σ. That is consistent with SN intrinsic scatter (D1 needed σ_extra = 0.08).
- Verdict under rule K-P2: **INCONCLUSIVE.**
  - Combined z_P2 = 3.31 < 4.
  - The independent gate, blind D2 alone at ≥ 2.5, *is* met (3.50).

**Prior art credited.**
- Li+25 compiled D1 and showed that the CCHP/SH0ES split is SN sample selection: their 11 left-out SNe give 74.1, and
  TRGB − Cepheid = −0.003 ± 0.021.
- Garnavich+23 used the SBF-host SNe for H0, on the Cepheid zero point.
- Jensen+25 supplied the Cepheid-free SBF zero point.
- What is new here: the explicit same-scale Δ statistic with the P2 prediction, the cancellation design (P1, anchor and
  flow drop out), and the blind SBF arm on the TRGB zero point with Fornax removed to avoid double counting.

## 2. P1: power gate (stated before computing; no new statistic run)

- The scale symmetry (CHALLENGE.md §1) makes every relative test blind to P1.
- The non-SN, non-N4258 absolute distances at host-like distance are:
  - GW170817 (NGC 4993), with per-object σ_R ≳ 0.10 even with the VLBI inclination;
  - the NGC 4151 dust parallax (σ_R ≈ 0.17);
  - Hubble-flow megamasers, which have no same-galaxy stellar distance and already enter U2.
- The best ⟨R⟩ error is about 0.08 against a 0.068 separation, so power is below 1σ.
- P1 therefore rests on the existing N4258 host-like transfer (3.3σ) and on mechanism.

**Mechanism ledger for P1.** P1 needs one bias of −0.147 mag shared by Cepheids (young, disc, crowded), TRGB (old,
halo, uncrowded), JAGB and Miras. It must hit SN hosts at 15–40 Mpc but spare NGC 4258 at 7.6 Mpc. It must survive:
- HST vs JWST detectors (Riess+24);
- the N4258-anchored TRGB − Cepheid agreement (−0.003 ± 0.021, Li+25);
- the independent anchors.

Every physical candidate fails at least one of these:
- crowding (different for TRGB);
- count-rate nonlinearity (JWST ≠ HST; N4258);
- extinction (TRGB halos, NIR Wesenheit);
- metallicity/helium (the anchors span it).

None of these is a new kill; together they explain why no P1 mechanism exists.

## 3. The absolute-method split α3: mechanism tests

**M-ext (extinction).**
- In a BVI blackbody Θ fit, over-assuming E(B−V) by 0.05 *lengthens* the EPM distance by 2.5–5.0% (T = 5000–10000 K).
  The same error *shortens* the TRGB distance by 4.0% (A_F814W = 1.725 E).
- So R = D_EPM/D_ladder moves by at most 0.089 per 0.05 mag. The sign is the same in both rungs, so the two effects
  add in R; they do not cancel.
- Pre-registered threshold: 0.10 for ΔE ≤ 0.05 (the SFD − SF11 difference in NGC 6946). **REJECTED** as the split
  mechanism.
- It is a real partial lever, though. The low R(N6946) = 0.853 would need both rungs to have *under*-assumed E by about
  0.09 mag. This is a recorded caveat for NGC 6946, not a solution.

**M-het (heterogeneity of the ladder distances).**
- I took every published stellar distance for the six hosts:
  - M51: Cepheid 7.59 or TRGB 8.58;
  - NGC 6946: TRGB 7.72, 6.95, or their mean;
  - M81: 3.60, 3.73 or 3.85.
- R_SNII then ranges 0.851–0.939, and the split ranges **1.88–3.45σ** (18 combinations).
- The split survives every choice. The ladder distances of the non-calibrator SN II hosts do not explain it.
- **Recorded:** α3 is a real 2–3σ feature. Neither world has a mechanism for it.

**What 𝒲_L must then claim for α3.**
- **Under P2:** tailored SN II EPM is short by 8% everywhere. Host R = 0.918, and the flow gives 74.9 × 0.918 = 68.8.
  That is self-consistent. The non-SN-II c×t methods (1.096 ± 0.065) then fluctuate 1.5σ high.
- **Under P1:** EPM is 14% short in hosts but 8% short in the flow (a 1.2σ internal tension), while the non-SN-II
  methods agree (R ≈ 1.07).
- The only geometric check of full-spectrum SN II EPM, SN 1987A with SEAM (Q = 0.99 ± 0.055), disfavours an 8%
  short bias at 1.3σ and a 14% bias at 2.4σ. Its caveats: SN 1987A is a blue supergiant, and the code is 2002-era.

## 4. The strongest case *for* 𝒲_L (my prior, argued as hard as the data allow)

1. **U2.** The ladder-free absolute scale is 69.1 ± 1.1, against the ladder's 73.5 ± 0.81: 3.2σ (0.7–3.8σ across
   REVIEW_U2 selections). This is the only class of evidence that directly favours 𝒲_L, and it is absolute.
2. **The non-SN-II c×t methods** give R = 1.096 ± 0.065. That is 0.4σ from P1's 1.068 and 1.5σ from the ladder-right 1.0.
3. **The SN II EPM numbers** fit P2 *exactly* once EPM is allowed an 8% bias, and α3 shows such a bias exists, or that
   the host ladder distances are off.
4. **CCHP TRGB** gives 70.4 ± 1.9. But Li+25 reproduce that number as SN sample selection plus PV corrections, so it is
   weak support.

**Against 𝒲_L:**
- N4258 (3.3σ vs P1).
- The same-scale SN test (3.3σ vs P2; blind arm alone 3.5σ).
- The absence of any mechanism in either sub-world: every visible SN correlate is killed (K3, G6, G7, G7b); twins keep
  72.6; and no common stellar-indicator bias exists.

## 5. Status against the goals

- **(a)** Not achieved. No ladder-side systematic with a mechanism was found. The P2 test points the other way: the
  non-calibrator SNe on the same scale are not flow-like.
- **(c)** Not achieved at ≥ 4σ. The strongest no-go delivered is:
  - **"𝒲_L-P2 is excluded at 3.3σ by a test in which every ladder and anchor error cancels, and 𝒲_L-P1 at 3.3σ by
    N4258. No public dataset can push P1 past ~3.7σ until new absolute host distances exist."**
  - Neither sub-world survives at better than about 1 in 1000 *on its own test*. But the class as a whole (P1 ∪ P2,
    and mixtures such as half P1 and half P2) is not excluded at 4σ.
  - A 50/50 mixture of P1 and P2 halves both predictions:
    - for the same-scale test, Δ = −0.086, which the combined Δ = −0.035 ± 0.041 disfavours at only 1.2σ;
    - for N4258, 0.074 mag, which −0.028 ± 0.043 disfavours at 2.4σ.
  - Mixtures are therefore the weakest point of the no-go. The combined mixture penalty is about 2.7σ (√(1.2² + 2.4²)).
- **Decisive data to come.**
  - P2: more SNe Ia in TRGB/JAGB/SBF hosts. σ(Δ) scales as about 0.04 × √(35/N), and the target is σ ≤ 0.035.
  - P1 and the mixtures: absolute host distances (LSST lensed SNe Ia, per the CHALLENGE §5 schedule; more kilonovae
    and sirens; tailored EPM in M101 or NGC 4258 hosts).

## 6. Caveats

- D1 is not blind (PREREG §0). The verdict carries a blind-arm gate for that reason. D2 alone gives 3.5σ.
- D2's zero-point transfer uses Jensen+25's *mean* recalibration shift (−0.011), plus a per-galaxy 0.04 term. The exact
  per-galaxy colour terms were not applied.
- The released Pantheon+ diagonal includes PV-like terms for some z < 0.01 rows. These were kept (conservative), and
  they are why the achieved σ(D2) = 0.075 is larger than the planned 0.065.
- Joint D1–D2 SN-systematic covariance between Li+25's mean magnitudes and the Pantheon+ rows was neglected. The
  calibration systematics are common to both groups and largely cancel in Δ.
- P2's own definition matters:
  - A P2 whose offset follows SH0ES sample membership is what is tested.
  - A P2 tied to a host property shared by spirals without R22 Cepheids (M66, N4414, N4457, N4666, N7814) is tested
    by the by-host sensitivity, which is weaker (2.43σ).
  - A volume-wide P2 is tested by D2 at D > 40 Mpc (3.38σ) and by T1.
- The informational combinations (Fisher) mix tests of different quality (SN 1987A SEAM is 2002-era). They are not
  pre-registered verdicts.
