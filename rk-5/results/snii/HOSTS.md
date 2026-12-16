# Census of SN II in ladder hosts against the pre-registered S2 data criteria (2026-12-16 ~08:00 UTC)

**Criteria (PLAN.md §S, S2).** Each must be met:
- ≥ 2 spectra in the first ~30 d;
- BVI (or gri) photometry;
- explosion epoch t0 known to ≤ 2 d;
- a Cepheid or TRGB distance to the host itself.

**Data source.** All data come from the Open Supernova Catalog (astrocatalogs GitHub mirror). WISeREP and TNS return 403 from this environment.

**Candidate list.** Taken from:
- de Jaeger+22 (2203.08974), Table 1: the 13 SN II calibrators with Cepheid, TRGB or geometric host distances;
- the H0DN report (2510.23823), App. A.3.2;
- Polshaw+15 (1509.00507);
- Csörnyei+23b (2302.03112).

| Host | SN | Ladder distance | Data in OSC | t0 | Status |
|---|---|---|---|---|---|
| NGC 1637 | 1999em | Cepheid (Leonard+03), JAGB (Van Dyk+26) | published tailored EPM (Vogl+20) | ±~1 d | **in R** (published) |
| M51 | 2005cs | Cepheid (C23), TRGB (McQuinn+17) | published tailored EPM (C23) | ±~0.5 d | **in R** (published) |
| NGC 6946 | 2004et, 2017eaw | TRGB (Anand+21) | published tailored EPM (C23b) | ±~1 d | **in R** (published) |
| M95 / NGC 3351 | 2012aw | Cepheid (KP, optical), TRGB (Sakai+04) | 57 spectra (daily 1–29 d), BVI to ~20 d | 56002.1 ± 0.8 | **reachable** (new) |
| M74 / NGC 628 | 2013ej | TRGB (Jang & Lee 14; McQuinn+17) | 122 spectra (3–38 d), BVI (Yuan+16) | 56496.9 ± ~1 | **reachable** (new) |
| NGC 3184 | 1999gi | Cepheid (optical), TRGB | spectra at ~0–3 d and ~30–39 d after explosion | ±3 d | fails t0 ≤ 2 d |
| NGC 3184 | 2016bkv | same host | 1 spectrum in OSC | well constrained | fails: spectra |
| NGC 7793 | 2008bk | TRGB (Anand+21) | spectra from +15 d after first photometry | poor (80 d gap) | fails t0 |
| NGC 1559 | 2009ib | Cepheid (SH0ES) | spectra at ~2 d and 32–34 d only | ±3.1 d | fails t0 and spectra |
| NGC 3938 | 2005ay | none of its own (de Jaeger used NGC 3982; H0DN removed it) | spectra at 13–19 d | — | fails: no own-host distance |
| NGC 4151 | 2018aoq | Cepheid (Yuan+20) | 1 spectrum, sparse photometry | — | fails: spectra |
| NGC 4258 | 2014bc | maser (geometric anchor) | first spectra at +44 d and +52 d (discovered late) | 56754.9 ± 1.5 | fails: no spectra in the modelling window |
| NGC 976 | 2020yyz | Cepheid (SH0ES) | no photometry or spectra in OSC | — | fails: data |
| NGC 2403 | 2004dj | Cepheid, TRGB | discovered on the plateau, no early spectra | poor | fails |
| NGC 1448 | 2003hn | Cepheid (SH0ES) | spectra at 18–29 d after first photometry | ~±10 d | fails t0 |
| NGC 3627 | 2009hd | TRGB | heavily reddened, 1 spectrum | — | fails |
| M101 | 2023ixf | Cepheid (SH0ES) | not in OSC (post-freeze); CSM interaction throughout the photospheric phase (Dessart+26) | ±<1 d | fails: data, and "normal SN" pre-selection |
| NGC 3621 | 2024ggi | Cepheid, TRGB | not in OSC; early CSM interaction | ±<1 d | fails: data |
| M61 / NGC 4303 | 2008in, 2020jfo | none (EPM and SCM only) | published tailored EPM (C23b) | — | fails: no ladder distance |

**Result.**
- Reachable hosts: 3 published + 2 new = **5**.
- The pre-registered programme-level condition for S3 is N ≥ 6. It **cannot be met** with data reachable from here.
- S3 is therefore KILLED by data availability, whatever S1 gives. This is recorded now, before any S2 computation.
- S1/S1b remain worth finishing. They are a cross-code test of tailored EPM itself, the method behind the ladder-free H0 = 74.9 ± 1.9 (Vogl+25). U2 named that value the main counter-evidence to a ladder-free H0 near 69.
- If S1 passes, S2 for 2012aw and 2013ej is exploratory and is labelled post-kill. It would extend R_SNII from 3 to 5 hosts.
