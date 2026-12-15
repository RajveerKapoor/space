# RK-4 · The Hubble tension after Gaia DR4

**Question.** Gaia DR4 was released on 2 December 2026. This project asks four things:

1. What does DR4 do to the Milky Way (MW) Cepheid anchor of the SH0ES distance ladder?
2. Does DR4 settle the 2026 dispute over distance priors?
3. How robust is the ladder's H0 to removing data, and which data drive it?
4. How large is the tension once every data-driven correction we can find is applied together?

**Paper:** [paper/paper.pdf](paper/paper.pdf) · **Research log (every step, bugs and dead ends):** [LOG.md](LOG.md) ·
**Claims register:** [CLAIMS.md](CLAIMS.md) · **Independent adversarial review:** [review/ADVERSARIAL_REVIEW.md](review/ADVERSARIAL_REVIEW.md)

H0 is in km/s/Mpc throughout.

## Results

| # | Result | Number |
|---|---|---|
| 1 | Gaia DR4 independently confirms the EDR3 Cepheid parallax offset that Riess+21 fitted (−14 ± 6 µas) | DR4 − EDR3 = **−11.9 ± 2.7 µas** (61 stars) |
| 2 | Cluster test with our own DR4 membership: no significant bright-star bias left in DR4 | Cepheid − cluster = **−4.9 ± 3.4 µas** (17 clusters) |
| 3 | DR4 MW anchor over 18 variants: tension neither removed nor increased | three-anchor H0 = **72.3 – 73.2** |
| 4 | The volume-prior shift (Högås & Mörtsell 2026) is mostly a degeneracy between the prior and a free zp; DR4 plus a cluster-pinned zp shrinks it 2.8× | **−0.019 mag = −0.28 in H0** |
| 5 | Exact leave-one-host-out influence, calibrated on 400 mocks: one anomalous host, NGC 5584 / SN 2007af. Its SN is 0.34 ± 0.09 mag too faint for its Cepheid distance, almost equally in B, J and H, so it is not a dust error | ΔH0 = **−0.68 ± 0.17**, z = −3.9, look-elsewhere **p = 0.003** |
| 6 | Adversarial deletion: hosts that must be removed (most H0-lowering first) | **7/37** for < 3σ, **12/37** for < 2σ, **27/37** to reach Planck |
| 7 | Inverse ladder with a free-form H(z) (DESI DR2 BAO + Pantheon+, r_d = 147.09) | H0 = **67.56 ± 0.67**; if the ladder is right, r_d must be **136.3 ± 2.1 Mpc** |
| 8 | Tension budget with every correction above applied | H0 = **72.41 ± 1.08**: **3.6 – 4.6σ** vs CMB, **3.8σ** vs inverse ladder; no combination falls below 3σ |

**Bottom line.** The Hubble tension survives Gaia DR4. The data-driven corrections found here reduce it from
5.0σ to roughly 4σ but not to 3σ.

The most specific new finding is SN 2007af. It is the one calibrator that the SH0ES covariance does not explain,
and it raises H0 by about 0.7 on its own.

I first suspected a dust-correction error: its host has a measured, Milky-Way-like R_V ≈ 3.6. A near-infrared test
rules that out, because the SN is about 0.3 mag faint in B and J alike. Two explanations are left:

- an intrinsically under-luminous SN;
- an NGC 5584 distance about 0.2–0.3 mag longer than the Cepheids give. JWST Cepheids disfavour this, but one of two
  JWST TRGB solutions (31.95 ± 0.08) leaves room for it.

Deeper JWST TRGB/JAGB imaging of NGC 5584 would decide between them.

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
    inverse_ladder.py        DESI DR2 + Pantheon+ with piecewise-linear H(z)
    tension_budget.py        all ladder variants vs early-universe and inverse-ladder references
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
python3 host_scatter.py 400 && python3 host_mismatch.py && python3 inverse_ladder.py && python3 tension_budget.py && python3 make_figures.py
```

The Gaia queries (`gaia_fetch.py`, `cluster_dr4.py`, `cluster_cepheids_dr4.py`) need the ESA Gaia archive. Their
outputs are committed in `data/cepheids/`.
