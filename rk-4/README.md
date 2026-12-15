# RK-4 · The Hubble tension after Gaia DR4

**Question.** Gaia DR4 was released on 2 December 2026. This project asks four things:

1. What does DR4 do to the Milky Way (MW) Cepheid anchor of the SH0ES distance ladder?
2. Does DR4 settle the 2026 dispute over distance priors?
3. How robust is the ladder's H0 to removing data, and which data drive it?
4. How large is the tension once every data-driven correction we can find is applied together?

**Paper:** [paper/paper.pdf](paper/paper.pdf) · **Research log (every step, bugs and dead ends):** [LOG.md](LOG.md) ·
**Claims register:** [CLAIMS.md](CLAIMS.md) · **Independent adversarial review:** [review/ADVERSARIAL_REVIEW.md](review/ADVERSARIAL_REVIEW.md)

H0 is in km/s/Mpc throughout.

## Results (revised after an independent adversarial review)

The first version of this project made one claim that its own table contradicted: "no combination falls below 3σ".
An adversarial review caught it, along with several overstatements. Everything below is the corrected version.
[LOG.md §10](LOG.md) lists each change, and the review is kept unedited in `review/`.

| # | Result | Number |
|---|---|---|
| 1 | Gaia DR4 vs the EDR3 Cepheid parallax offset that Riess+21 fitted (−14 ± 6 µas). Consistent, but not an independent check: it is a difference of two bias models on overlapping data | DR4 − EDR3 = **−11.9 ± 3.1 µas** (61 of 74 stars) |
| 2 | Cluster test with our own DR4 membership | Cepheid − cluster = **−4.9 ± 3.4 µas** (subsets −3.2 to −7.8); the field self-calibrated zp disagrees at **2.6σ** |
| 3 | DR4 MW anchor (R22 slope and metallicity, errors scaled; zp free / combined / fixed at cluster value / fixed 0 / cluster Cepheids) | ΔM = −0.041 to +0.039 mag; H0 = **72.4 – 73.6**. Only the self-calibrated zp lowers H0 |
| 4 | The volume-prior shift (Högås & Mörtsell 2026) in a toy model without a selection function: mostly a degeneracy between the prior and a free zp | −0.071 (EDR3, zp free) → **−0.004 mag** with the DR4 zp fixed |
| 5 | Exact leave-one-host-out influence: one anomalous host, NGC 5584 / SN 2007af. Its SN is 0.34 ± 0.09 mag too faint for its Cepheid distance | ΔH0 = **−0.68 ± 0.17**, z = −3.9 (−3.0 to −3.9 under SN error-model variants); exact look-elsewhere **p = 0.0019** one-sided |
| 6 | Near-infrared test of a dust explanation: the faintness is about equal in B and J | colour deviation B−J = **+0.00 ± 0.13** vs dust prediction +0.24: dust alone disfavoured at only **1.5–1.9σ** |
| 7 | Adversarial deletion: hosts that must be removed (most H0-lowering first) | **7/37** for < 3σ vs Planck (the review's swap search confirms: 6 hosts still leave 3.19σ), **12/37** for < 2σ, **27/37** to reach Planck |
| 8 | Inverse ladder (flat, r_d-calibrated, free late-time H(z); DESI DR2 BAO + Pantheon+) | M_B = **−19.425 ± 0.015** (node-robust); ΔM_B = **0.169 ± 0.033 (5.1σ)**; if the ladder is right, r_d = **136.1 ± 2.0 Mpc** |
| 9 | Tension budget: 33 combinations of anchor × volume prior × SN 2007af treatment, with the host scatter refitted for each | H0 = **71.3 – 73.6**. Minimum tension: **3.4σ** vs Planck, **3.8σ** vs SPT+ACT+Planck, **3.5σ** vs the inverse ladder, **2.7σ** vs P-ACT-LB+DESI DR2 |

**Bottom line.** The Hubble tension survives Gaia DR4. In the preferred specification it is H0 = 73.05 ± 1.20:
4.3σ against Planck, 4.7σ against SPT+ACT+Planck, 3.8σ against P-ACT-LB+DESI DR2 and 4.4σ against the inverse
ladder in M_B. No single correction found here takes it below 3σ against any reference. It falls below 3σ (to
2.7–3.0σ) in 3 of 33 combinations, only against P-ACT-LB+DESI DR2, and only when two permissive choices are stacked:
the self-calibrated DR4 zero point, which the cluster test disfavours at 2.6σ, and a toy volume prior.

The most specific new finding is SN 2007af. It is the one calibrator that the SH0ES covariance does not explain,
and it raises H0 by about 0.7 on its own. The other 36 hosts are fully consistent with the covariance
(Σz² = 27.9, p = 0.83).

I first suspected a dust-correction error, then said a near-infrared test ruled it out. The review showed that "ruled out" was too
strong: the distance-free colour test disfavours dust alone at only 1.5–1.9σ. Three explanations remain open:

- an intrinsically under-luminous SN;
- an NGC 5584 distance about 0.2–0.3 mag longer than the Cepheids give. An independent HST Cepheid reanalysis and one
  JWST TRGB solution disfavour this, but the other JWST TRGB solution (31.95 ± 0.08) would cut the anomaly to about 1.3σ;
- residual dust.

Deeper JWST TRGB/JAGB imaging of NGC 5584, and stretch-corrected NIR photometry of SN 2007af, would decide between them.

## What this is not

- **It does not resolve the Hubble tension**, and it does not claim to.
- **The tension budget is a set of variants, not a posterior.** Each variant is an exact refit of the public R22
  linear system, and the published R22 inputs (photometry, crowding corrections, SN standardization) are used as
  given.
- **One systematic is open and not addressed here:** whether legacy and DES supernovae are consistent (Nájera,
  Banik & Desmond 2026). It could move the inverse ladder by several km/s/Mpc.

## Layout

```
rk-4/
  README.md  LOG.md  CLAIMS.md
  paper/      paper.html -> paper.pdf (render: node paper/render_pdf.js)
  figures/    fig1–fig4 (code/make_figures.py)
  results/    every table behind every number
  review/     independent adversarial review
  code/
    shoes.py                 SH0ES R22 GLS system (y, L, C), anchor variants
    parse_r21.py crossmatch.py gaia_fetch.py   MW Cepheid catalogue, DR3/DR4 cross-match (IDs as strings!)
    mwcal.py dr4_variants.py                  R21-style parallax-space PL fit, all DR4 variants
    cluster_dr4.py cluster_cepheids_dr4.py cluster_offset.py   R22b-style cluster test with DR4
    prior_test.py            hierarchical distance-prior test (flat-π / flat-µ / volume)
    robustness.py robustness_mocks.py         exact fast deletion, greedy adversarial deletion, mock null
    host_scatter.py host_mismatch.py          leave-one-host-out influence, mean-shift test, REML host scatter
    host_robust.py           Student-t host offsets (EM)
    nir_check.py             NIR (Galbany+23) colour test of the dust explanation for SN 2007af
    anchor_v2.py             MW anchor variants with R22 b, Z, scaled errors, fixed and combined zp
    inverse_ladder.py        DESI DR2 + Pantheon+ with piecewise-linear H(z)
    tension_budget.py        33 ladder variants vs early-universe and inverse-ladder references (M_B for the inverse ladder)
    make_figures.py
  data/       inputs; data/fetch_public_data.sh re-downloads the two large covariance files (SHA256SUMS)
```

## Reproduce

```bash
cd rk-4 && bash data/fetch_public_data.sh
```

```bash
cd code && python3 dr4_variants.py && python3 prior_test.py && python3 robustness.py hosts && python3 robustness.py calsn && python3 robustness.py flow && python3 robustness_mocks.py 60 1
```

```bash
python3 host_scatter.py 400 && python3 host_mismatch.py && python3 host_robust.py && python3 nir_check.py && python3 inverse_ladder.py && python3 anchor_v2.py && python3 tension_budget.py && python3 make_figures.py
```

The Gaia queries (`gaia_fetch.py`, `cluster_dr4.py`, `cluster_cepheids_dr4.py`) need the ESA Gaia archive. Their
outputs are committed in `data/cepheids/`.
