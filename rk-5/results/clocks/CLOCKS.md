# Oldest-object clocks: lower bounds on the age of the Universe

Compiled 2026-12-15. Data: `clocks.csv` (98 rows), every number checked against the arXiv abstract or full text (all `verified = yes`). Row notes flag [Fe/H] values not taken from the paper itself.

**Conventions.**
- Ages as published, including confidence level (Hansen's WD errors are 95%).
- "95% LB" = mean − 1.645σ, stat and sys in quadrature unless stated.
- No formation delay added (object ages need ≥0.2 Gyr more); rows with `includes_formation_delay = yes` are already t_U.

## Best lower bound per clock class

| Class | Best measurement | Error budget | 95% LB on t_U (no delay) |
|---|---|---|---|
| A. GC MSTO / full CMD | Oldest metal-poor GC component: 13.61 ± 0.25 stat ± 0.23 sys (Valcin+26, 2603.04872) | 0.34 in quadrature; 0.48 added linearly | **13.05** (quadrature), 12.82 (linear). GC-III: 13.39 ± 0.10 ± 0.23 → 12.98 (2503.19481). Single cluster, M92: 13.80 ± 0.75 → 12.57 (2306.02180) |
| B. Field MSTO/SGB | Oldest of 146,810 LAMOST/Gaia stars: 13.80 +0.20/−0.16 ± 0.4 (Banik+26, 2607.00764) | 0.43 on the low side | **13.09** (quadrature), 12.88 (linear). Tomasetti+25: 13.6 ± 1.0 ± 1.3 → 10.9 (2509.02692) |
| C. WD cooling | NGC 6397: 12.93 +0.37/−0.21 plus ~0.5 model (1512.03114); 12.8 +0.5/−0.75 (1507.08806); 13 with no error (JWST, 2405.01631). NGC 6752: 12.7–13.5 (2211.02391). Halo WD J1312−4728: 12.41 ± 0.22 (2101.03341) | Dominated by cooling physics. The choice of conductive opacity alone moves NGC 6752 from 13 to 10.7 Gyr | **≈12.0** (NGC 6397 per Campos; J1312 stat only). 11.0 (Hansen 2007, 95%). Pure cooling-age floors: 10.3–10.5 (1810.03536, 0901.2950) |
| D. Detached EBs | 47 Tuc: 12.0 ± 0.5 (Thompson+20, 2001.01481). NGC 6362: 11.83 ± 0.52 (2505.02969). ω Cen OGLEGC-17: 11.10 ± 0.67 | Depends on assumed [Fe/H] and Y | **11.2** (47 Tuc). M55 V54 gives 13.3–14.7 with no formal error (1403.6325). No EB age exists for NGC 6397 or M92 |
| E. Asteroseismology | HD 140283: 14.2 ± 0.4 (2510.11532), but an independent re-modelling gives ~13 (2603.03450). KIC 8144907 ([Fe/H] = −2.66): 12.0 ± 0.6 ± 0.4 (2407.17566) | Individual-frequency modelling only | 13.5 (HD 140283, stat only, single pipeline). **10.8** robust (KIC 8144907). HD 128279: 12.52 ± 1.05 (2507.01091) |
| F. Nucleocosmochronometry | RAVE J2038−0023: 13.0 ± 1.1 (1706.02934). HE 1523−0901, U-based only: 13.4 (obs 0.8, atm 0.9, PR 1.8) (astro-ph/0703414). J2213−5137: 13.6 ± 2.6 (2406.02691) | Production ratios (PR) dominate; 2–5 Gyr per star (Shah+23, 2301.11945) | **11.2** (J2038). 9.8 (HE 1523). Th/U decay-chain feeding could shift ages by up to ~5 Gyr (2610.14526) |

The 13.61 ± 0.25 ± 0.23 value that Cooray & Melchiorri cite (2611.38373, ref. [161]) resolves to Valcin+26 GC-IV. **Caveat:** in Sec. 3.1 of GC-IV, 0.25 Gyr is the *intrinsic dispersion* σ_old of the oldest mixture component, but Sec. 3.3 then quotes it as the statistical error on its mean. The 95th-percentile age is t95 = 13.95 +0.32/−0.29.

## Do the clock classes agree?

Same-cluster comparisons (Gyr; σ uses the published errors; Hansen's 95% errors are halved to 1σ):

| Cluster | MSTO | WD cooling | EB | Tension |
|---|---|---|---|---|
| NGC 6397 | 12.6 ± 0.7 (Correnti+18); 12.9 ± 0.1 ± 0.8 (Gontcharov+23); 13.4 ± 0.7 ± 1.2 (Brown+18); 13.08 ± 1.21 (GC-III); 13.00 ± 0.25, fit only (VandenBerg+13) | 11.47 ± 0.47 (95%, Hansen+07); 11.7 ± 0.3 (95%, Hansen+13); 12.8 +0.5/−0.75 (Torres+15); 12.93 +0.37/−0.21 (Campos+16); 13 (JWST, Bedin+24) | none (V32 gives no age) | Hansen+07 vs MSTO: 1.4–1.7σ with MSTO systematics included; 4.4σ only against VandenBerg's fit-only error. Post-2015 WD ages agree within 1σ |
| M4 | 11.50 ± 0.38 (VB13); 12.0 ± 1.4 (Bedin+09); 13.24 ± 0.78 (GC-III) | 12.7 ± 0.7 (2σ, Hansen+02); 12.1, 95% LL 10.3 (Hansen+04); 11.6 ± 0.6 (Bedin+09); 12.2 ± 0.5 (JWST, relative to NGC 6397, Bedin+25) | 11.2–11.3 (V66/V69, Kaluzny+13; CMD ~12) | WD–EB–VB13 agree. GC-III sits 0.6–1.6σ above the WD ages |
| 47 Tuc | 11.75 ± 0.25 (VB13); 11.89 ± 0.84 (Ying+25); 11.8, 3σ range 10.4–13.4 (Brogaard+17); 12.92 ± 0.41 (GC-III) | 9.9 ± 0.7 (95%, Hansen+13); ~12.0 (García-Berro+14); 10.95–11.31 (Campos+16); 11.8 ± 0.5 (JWST, Salaris+25) | 11.25 ± 0.21 ± 0.85 (Thompson+10); 10.39 ± 0.54 (revision in Hansen+13); 12.0 ± 0.5 (Thompson+20); 11.36 ± 0.81 (Ying+25) | Hansen+13 WD is 2.2σ (Ying), 3.4σ (EB 2020), 4.3σ (VB13) and 5.2σ (GC-III) too young. JWST WD vs MSTO/EB: ≤0.3σ; vs GC-III: 1.6σ |
| NGC 6752 | 12.50 ± 0.25 (VB13); TO bracketed by 12.5–14.0 (Bedin+23); 10.94 ± 0.66 (GC-III) | 12.7–13.5 with Cassisi 2007 opacities; 10.7 with Blouin 2020 opacities (Bedin+23) | — | GC-III MSTO is 2.7σ *younger* than WD |
| M92 | 13.80 ± 0.75 (Ying+23); 13.07 ± 0.56 (GC-III); 12.75 ± 0.25 (VB13); 13.1 ± 1.5 (O'Malley+17) | none (too distant) | none | MSTO only |

**Relative ages.** NGC 6397 − 47 Tuc: WD 2.0 ± 0.5 (Hansen+13), 1.98 +0.44/−0.26 (Campos+16); MSTO 1.25 ± 0.35 (VB13), 0.16 ± 1.28 (GC-III). NGC 6397 − M4: WD 0.8 ± 0.5 (Bedin+25); MSTO 1.5 ± 0.5 (VB13).

**Halo field.** WD ages 10.9 ± 0.4 (internal; Kilic+19), 11.4 ± 0.7 (Kalirai 12, tied to M4 = 12.5), ~12 ± 0.5 (Torres+21); oldest single WD 12.41 ± 0.22. These sit 1.4–2.9 Gyr below the field MSTO end-point (13.8), but trace recently formed WDs and a GES-dominated local halo (seismic GES 9.7 ± 0.6, Montalbán+21): not a same-population test.

**Are WD ages systematically younger than MSTO ages?** Historically, yes: by 1–2 Gyr for analyses that used Hansen (1999) cooling models (NGC 6397, 47 Tuc). Recent work largely reconciles them:
- **Updated cooling models:** LPCODE with residual H burning (Torres+15), Romero DA models (Campos+16) and BaSTI (Salaris+22, used by Bedin/Salaris with JWST).
- **Distance/reddening:** shift WD ages by 0.36–0.45 Gyr (Campos+16); Brogaard+17 agrees with the WD age given its EB distance.
- **Crystallisation:** latent heat is confirmed in the NGC 6397 LF (Winget+09).
- **²²Ne sedimentation + C/O phase separation:** fixed metal-rich open cluster NGC 6791 (6 → 8 Gyr, 1005.2272); not invoked for metal-poor GCs in papers checked.
- **Axions:** 47 Tuc best fit has none; g_aee ≤ 0.81×10⁻¹³ (2511.21676).
- **Largest remaining WD systematic:** electron-conduction opacities (±~2.4 Gyr in NGC 6752), followed by H-envelope thickness (2507.22046).

**Cross-class, oldest objects.**
- A (13.61 ± 0.34) and B (13.80 ± 0.43) agree.
- C (oldest WD clusters ~13.0 ± 0.5) agrees with A at ~1σ; E and F agree within their large errors.
- D cannot test the oldest clusters (EB clusters are younger); in 47 Tuc it agrees with A and C.

## Caveats

1. GC-IV's ±0.25 may be a population width, not an error on the mean. GC-III per-cluster ages differ from other MSTO work by up to 2 Gyr (NGC 6752): per-cluster errors look underestimated.
2. Field ages depend on isochrones, α-enhancement and He (MIST +0.5 Gyr; ignoring α up to +2 Gyr; Xiang & Rix). Banik's ±0.4 sys is an estimate.
3. Valcin and Tomasetti t_U rows already include 0.2 Gyr delay; do not add it twice.
4. WD ages hinge on cooling physics and IFMR; halo-WD samples are biased young; M92 has no WD age.
5. EB ages assume [Fe/H] and Y; no EB age in NGC 6397, M92 or M15.
6. Seismic scaling relations overestimate metal-poor giant masses (apparent ~7 Gyr halo; Matsuno+21). Only individual-frequency ages are usable; HD 140283 differs by 1.2 Gyr between pipelines.
7. Nucleochronometry depends on production ratios; actinide-boost stars give negative Th/Eu ages; decay-chain feeding not yet included.
