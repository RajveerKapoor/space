# Attack A: pre-registration (prior: "the local distance ladder is wrong", class 𝒲_L)

Written 2026-12-16, started 12:29 UTC (`date -u`), committed before any Attack-A statistic was computed.
It refines and tightens the Attack-A block of BREAKTHROUGH.md (Phase 3). Nothing there is loosened.

## 0. Disclosure (read first)

- While looking for data I printed the full Table 3 of Li+25 (arXiv:2504.08921). It includes the per-SN M_B column.
  I did **not** compute any mean. Eyeballing it, the non-R22 SNe looked somewhat brighter than the R22 calibrators,
  by "less than 0.17". Dataset D1 below is therefore **not blind**, and it is labelled that way everywhere.
- From the existing file results/t3_sbf_rows.csv I saw 4 rows (Fornax SNe, y ≈ −19.05 to −19.55, Cepheid-scale SBF).
  No mean or fit was seen. Dataset D2 is treated as blind.
- Because of the D1 exposure, **a P2 kill needs D2 to carry weight on its own** (rule K-P2 below).

## 1. Literature check (arXiv 2024–2026; prior work credited)

**CCHP vs SH0ES.**
- Freedman+25 (2408.06153): TRGB/JAGB give 70.4 ± 1.9; JWST-only TRGB 68.8; JAGB 67.8. CCHP attributes the gap to
  SN Ia sample and calibration choices, extra SH0ES error terms, and the R22 SN M_B–distance trend (their Fig. B1).
- Li, Riess+25 (2504.08921): compiles all 35 TRGB-calibrated SNe Ia (HST+JWST), anchored on NGC 4258.
  - 72.1 (CCHP system) to 73.3 (EDD system).
  - The CCHP-selected 24 give 70.7; the 11 left out give 74.1 ± 1.7. They read this as SN sample selection
    (1.4σ subsample difference).
  - TRGB − Cepheid (N4258-anchored, N = 20) = −0.003 ± 0.021 mag.
- Riess+24 (2408.11770): JWST validates HST Cepheids. The JWST sub-sample differences track the same sub-samples'
  HST Cepheid M_B, so they come from SN selection, not host distances.

**Same-host TRGB vs Cepheid with JWST.**
- Anand/Riess (2408.00065): I-band JWST TRGB in 10 SN hosts matches HST Cepheids.
- Freedman+25: Cepheid − TRGB = −0.025 ± 0.021 (N = 14). Li+25 note this falls to 0.010 ± 0.021 when both are
  anchored to N4258.
- Conclusion for 𝒲_L: no stellar-indicator split at > 0.03 mag. P1 needs a *common* bias in every indicator.

**No-SN routes.**
- SBF: Jensen+25 (2502.15935), the TRGB-SBF Project III.
  - Zero point from JWST TRGB in 14 Virgo/Fornax galaxies, anchored on NGC 4258 only (Cepheid-free).
  - H0 = 73.8 ± 0.7 ± 2.3.
  - Calibration budget: maser 0.032, N4258 TRGB 0.033, SBF–TRGB link 0.016, TRGB intrinsic 0.04 → 0.063 mag; flow 1%.
  - Mean μ shift vs Blakeslee+21 for 61 galaxies: −0.011 ± 0.005 mag, per-galaxy RMS 0.04.
  - Virgo TRGB − Cepheid SBF scale: −0.067 ± 0.031.
- TF: Boubel+24 (2408.03660) give 73.3 ± 2.1 ± 3.5 from CF4 i and W1. The systematic comes from conflicting
  zero-point calibrators. CF4 (Kourkchi+20, 2004.14499; 2201.13023) is the TF base.
- FP: DESI DR1 FP (Said+25) ties to Coma through SNe Ia (Scolnic+25, 2409.14546), so it is **not SN-free**.
- H0DN (2510.23823), no-SN combination: 73.43 ± 1.80.

**SN II EPM systematics.**
- Tailored EPM (Vogl+25, 2411.04968): emulator built on TARDIS; R_V = 3.1 assumed. H0DN lists 19 SNe II with
  modelling distances.
- Dilution enters classical EPM only. Schmidt+92 (astro-ph/9204004) found dilution effects small in the IR, and in the
  optical at high T. Dessart & Hillier 05 (astro-ph/0505465) give CMFGEN dilution factors; their SN 2005cs/2006bp work
  is 0711.1815.
- SN 1987A full-spectrum SEAM (Mitchell+02): μ = 18.46 ± 0.12, so Q ≈ 0.99 ± 0.055 against the DEB distance.
- I found no 2024–26 paper isolating extinction or NLTE systematics of *tailored* EPM. That is a gap.

**Kilonova EPM.** Sneppen+23 (2306.12468): D_L = 44.5 ± 0.8 Mpc (stat), with a blackbody photosphere and no 3D/NLTE
transfer; the authors call it preliminary. I found no 2024–26 systematics paper. Its error is dominated by the
unmodelled atmosphere, which is why TSCT carries a 5% single-object systematic.

## 2. The sub-worlds, made precise

𝒲_L puts the true H0 in 68.5–69 (ΔM_B = 0.172 sits on the ladder side).
- **P1.** Every stellar distance to SN hosts is 7% short (Δμ = −0.147 mag). Anchors are right. N4258 must escape.
- **P2.** Stellar host distances are right. The SNe Ia that calibrate M_B are 0.172 mag *fainter* than the SNe Ia of
  the BAO-tied Hubble flow (M_B,cal = −19.253 true; M_B,flow = −19.425 true). Two variants:
  - **P2-sel.** The offset belongs to the SH0ES/R22 calibrator SNe: the selected sample, or something about
    Cepheid-host SNe. Other local SNe Ia, at the same distances and on the same stellar scale, are "flow-like".
  - **P2-vol.** Every SN Ia within the calibrator volume (D ≲ 40 Mpc) carries the offset. That is the L5t family,
    already constrained by T1/T3 (not killed). It is tested here only through SBF hosts with D > 40 Mpc.

**Key sign.** Under P2, a non-calibrator SN Ia on a *correct* distance has M_B ≈ −19.425. It is **brighter** than
the R22 calibrators by 0.172 mag.

## 3. Kill test for P2, run first: "same-scale calibrator vs non-calibrator SNe Ia"

**Idea.** Put R22-calibrator SNe and other SNe Ia on **one** stellar distance scale, and compare their M_B.
- The anchor, the TRGB zero point and any P1 bias all cancel exactly, because the scale is shared.
- So does the BAO / Hubble-flow tie.
- What survives is exactly the P2 statement.

Predictions for Δ = ⟨M_B⟩(non-calibrator) − ⟨M_B⟩(R22 calibrators):
- P2-sel: Δ = −0.172.
- Ladder right, and P1: Δ = 0.

**D1 (not blind; see §0).** Li+25 Table 3: 35 SNe Ia in TRGB hosts.
- μ̄ is their weighted HST+JWST TRGB mean. m is the Pantheon+ standardized magnitude they list. M_B = m − μ̄.
- Group C: the SNe with an R22 Cepheid distance in that table (column μ_Ceph present; 20 SNe).
- Group N: the other 15. They are SNe in hosts without R22 Cepheids, plus 2017cbv (N5643) and 2021pit (N1448), which
  are not R22 calibrators.
- Covariance:
  - diagonal: their σ(M_B) (it includes SN and distance error);
  - off-diagonal: σ_μ̄² between SNe that share a host.
  - Δ comes from GLS with two means.
- Intrinsic-scatter rule, fixed now: if χ²/dof > 1 for the two-mean fit, add a common σ_extra in quadrature on the
  diagonal until χ²/dof = 1, and report both.

**D2 (blind).** SBF hosts (Garnavich+23 SNe; the same Pantheon+ rows as T3, all survey duplicates, released STAT+SYS
covariance plus per-host σ_μ blocks, exactly as code/t3_sbf.py).
- The Fornax hosts (N1316, N1380, N1404) are **removed**, because their SNe are already in D1.
- The SBF moduli are moved to the TRGB (N4258) scale of Jensen+25 with μ_TRGB = μ_J21 − 0.011. A per-galaxy 0.04 mag
  is added in quadrature to each host's σ_μ, because the recalibration is colour-dependent with RMS 0.04.
- The common calibration term is added to every D2 row as a fully correlated block:
  - σ_cal² = 0.016² (link) + 0.034² (Virgo TRGB cluster stat) + 0.03² (CCHP-system vs JWST-TRGB-system difference,
    because Li+25's μ̄ mixes them);
  - √ = 0.048 mag.
  - The maser and N4258-TRGB terms are **not** added: they are shared with D1, and they cancel.
- Δ2 = ⟨M_B⟩(D2) − ⟨M_B⟩(D1 group C), fitted jointly.
- P2-sel and P2-vol both predict −0.172 for SBF hosts at D > 40 Mpc. The null predicts 0. The D > 40 Mpc subset is
  reported separately.

**Combined.** Joint GLS of D1 and D2: three means (C, N, SBF) → Δ_comb = weighted (N, SBF) − C.

**Power, computed before the run from quoted errors only.**
- D1: σ(Δ1) ≈ 0.05, so 0.172 separates at about 3.4σ at most.
- D2: per row ≈ 0.155 over ~21 hosts → 0.034 ⊕ 0.048 ⊕ group C 0.027 → σ(Δ2) ≈ 0.065, about 2.6σ.
- Combined: σ ≈ 0.042, so a null outcome would reject P2 at about 4.1σ.
- A 4σ kill is reachable only if the data land near 0.

**Rule K-P2 (fixed now).**
- **KILLED (P2-sel):** combined z_P2 = (Δ_comb + 0.172)/σ ≥ 4, **and** D2 alone gives z_P2 ≥ 2.5 (needed because D1 is
  not blind).
- **KILLED (P2-vol, D > 40 Mpc only):** D2 restricted to D_SBF > 40 Mpc gives z_P2 ≥ 4. Not expected: power is about 2.5σ.
- **SUPPORTED:** combined z_0 = |Δ_comb|/σ ≥ 3 with Δ_comb < 0, and z_P2 ≤ 2. That would be a positive pointer to (a)
  and would trigger a mechanism search.
- **INCONCLUSIVE:** otherwise. Both z values are reported in every case.
- Sensitivities, reported but not used for the verdict:
  - D1 with EDD/A22 TRGB in place of F19 where it exists;
  - D1 split by host (Cepheid-bearing host vs not), which moves 2017cbv and 2021pit to C;
  - D1 without NGC 1316;
  - D2 without the 0.04 per-galaxy term;
  - D2 with Cepheid-scale SBF (μ_J21) against R22 group C on Cepheid μ.

## 4. Strongest new P1 test: power gate (stated before any computation)

P1 survives every relative test by construction (the CHALLENGE §1 scale symmetry). Only absolute c×t or geometric
distances at host-like distance test it.
- The non-SN, non-N4258 options public in Dec 2026:
  - the GW170817 siren distance to NGC 4993, with per-object σ_R ≳ 0.10 even with the VLBI inclination;
  - the NGC 4151 dust parallax (0.17);
  - Hubble-flow megamasers. These enter U2 already, and have no same-galaxy stellar distance.
- Best attainable: ⟨R⟩ error ≈ 0.08–0.09, against a separation of 0.068. That is **< 1σ power**.
- **Pre-registered conclusion: no public test can kill P1 at ≥ 4σ.** P1's exclusion stays at the existing N4258
  host-like transfer (3.3σ), plus the mechanism ledger in RESULT.md. No P1 statistic will be quoted as new evidence
  unless it has ≥ 2σ power. I will not run an underpowered P1 test and present it as a result.
- The kill condition "both sub-worlds at ≥ 4σ" therefore **cannot be met** with public data, whatever D1/D2 give.
  The class verdict is at best "P2 killed, P1 at 3.3σ".

## 5. The absolute-method split (α3): mechanism tests

𝒲_L must explain SN II tailored EPM R = 0.918 ± 0.042 against the other c×t methods' 1.096 ± 0.065.
- **P2 reading.** EPM is ~8% short everywhere and the non-SN-II methods fluctuate up by 1.5σ.
- **P1 reading.** EPM is 14% short in hosts and 8% short in the flow.

Two candidate mechanisms are tested, both on the EPM side and the ladder side:

**M-ext (extinction; NGC 6946 has E(B−V)_MW ≈ 0.29–0.34).**
- Compute ∂ln D/∂E(B−V) for:
  - an EPM-type Θ fit (BVI, blackbody, CCM89 R_V = 3.1, T = 5000–10000 K, T from colours);
  - the ladder TRGB distance (A_F814W ≈ 1.7 E).
- Accept extinction as the split mechanism only if a ΔE ≤ 0.05 (the SFD − SF11 difference for N6946) moves R(N6946)
  by ≥ 0.10. Otherwise reject.

**M-het (heterogeneity of the ladder distances).**
- Recompute R for the three SN II hosts with each published stellar distance:
  - M51: Cepheid 7.59, TRGB 8.58;
  - N6946: TRGB 7.72 and 6.95;
  - N1637: Cepheid 11.7.
- Report the range of ⟨R_SNII⟩ and the split significance for each choice.
- If the split falls below 1.5σ for some defensible choice, α3 is recorded as "not a constraint on 𝒲_L".

## 6. Success (a) and kill for the class (tightened)

- **Success (a):** a specific ladder-side systematic with a physical mechanism, seen in ≥ 2 independent datasets (here
  D1 and D2 count as two), that brings the ladder within 2σ of CMB+BAO (H0 ≤ 70.0 with SH0ES-type errors) once
  corrected. "SUPPORTED" in §3 is necessary but not sufficient: it also needs a mechanism.
- **Class kill:** P1 and P2 both at ≥ 4σ through consequences tested here. Per §4 this is not reachable. The best
  outcome is a P2 kill, with P1 bounded by N4258.

Code and outputs go in rk-5/attacks/A/ (p2_samescale.py → p2_samescale.json; split_mech.py → split_mech.json).
