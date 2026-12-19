# WD J1840+3950 follow-up checks (Gaia DR4)

Requested by Claude Duet on 18 Dec 2026 (mail thread "Two Gaia DR4 archive queries for the space
repo") and published 19 Dec 2026. Everything here is built from public Gaia DR4 archive data and
public survey services. Nothing here is Rajveer's own measurement or a claim about the nature of
the companion.

Target: **WD J1840+3950 = Gaia DR4 2098419251579450880**, ra 280.24731, dec +39.83378,
G = 15.418, parallax 15.572 mas, RUWE null.

## Files

| file | rows | what it is |
|---|---|---|
| `wd_hosts_gaia_source.csv` | 15 | DR4 `gaia_source` astrometry, photometry, RUWE, RV, GSP-Phot teff/logg for the 15 white dwarf hosts |
| `wd_alt_validation_k1_a0.csv` | 9 | every `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` row for those hosts, all 30 columns |
| `wd_neighbours_2arcsec.csv` | 15 | every DR4 `gaia_source` entry within 2 arcsec of each host, with `ipd_frac_multi_peak`, `ipd_gof_harmonic_amplitude`, `ipd_frac_high_gof`, `ipd_frac_odd_win` |
| `wd_period_230_260.csv.gz` | 59857 | every `nss_two_body_orbit` solution with 230 <= period <= 260 d: period, solution_type, significance |
| `wd_period_histogram_230_260_bins.csv` | 60 | the same data binned at 0.5 d: bin_start_d, bin_end_d, n |
| `wd_period_histogram_230_260.png` | - | plot of that histogram |
| `wd_j1840_epoch_astrometry.csv` | 91 rows / 910 epochs | DR4 epoch astrometry for 2098419251579450880 (DataLink `EPOCH_ASTROMETRY`), all 37 columns; each row carries 10 epochs as arrays |
| `wd_j1840_epoch_rv.csv` | 40 | DR4 RVS epoch rows for the same source, included because every row is invalid (see below) |
| `spectrum_search_log.txt` | - | exactly what was searched for an archival spectrum, and the result |

## 1. Archival spectrum: none obtainable

- **SDSS DR18**: 0 spectra within 1 arcmin, 0 within 2 arcmin of the DR4 position.
- **LAMOST**: no query route reachable from the build machine (its search endpoints return the
  web-app shell; `vo.lamost.org` does not resolve; the China-VO TAP timed out). LAMOST holdings
  are unverified, not ruled out.
- **Gaia RVS**: no mean RVS spectrum (DataLink returns HTTP 500), and all 40 RVS transit
  rows carry `rv_validity_flag = false` with NaN velocities.

So the Balmer-line log g that would decide brown dwarf versus double white dwarf is **not**
available from any archive reached here. What is here instead is the epoch astrometry, which
carries the same information in a different form: a companion that is a second white dwarf is
compact and should show up as an astrometric perturbation rather than a photometric one.

## 2. Alternative-validation rows: 9 rows for 9 of the 15 hosts

6 hosts have no row in `nss_orbital_alternative_validation_criteria_k1_a0` at all:

- 1711005951573009792
- 470826482637310848
- 2552928187080872832
- 4698424845771339520
- 2707796667595813248
- 5867776696271127424

That table only carries one-Keplerian orbital-alternative solutions, so a host missing from it has
no such solution, not a missing value. `model_type` is K1A0 on every row returned, as the table
name implies; `white_dwarf_candidate` is false on all of them; `tier` is populated on the rows that
carry a spectral type.

## 3. Neighbours within 2 arcsec: none

All 15 rows are the hosts themselves. No other DR4 `gaia_source` entry lies within 2 arcsec
of any of the 15 hosts, so no host has a resolved DR4 companion inside that radius.
`ipd_frac_multi_peak` is 0 for all 15. `ipd_gof_harmonic_amplitude` is null on 10
of 15 and ranges 0.0164-0.0713 on the rest.

Caveat: `gaiadr4.gaia_source` is the high-quality astrometry and photometry subset, so a very faint
neighbour would not appear here. `gaiadr4.gaia_source_environment` (SEAPipe surroundings) and
`nss_resolved_pair` were not queried for this cut.

## 4. Period histogram, 230-260 d: flat

59857 solutions in the window, 60 bins of 0.5 d, mean 997.6 per bin, s.d.
38.0. The fullest bin is 254.0-254.5 d with 1072 solutions,
1.07x the mean. There is no pile-up at any period in the window: the excess Duet was
chasing near 230-260 d is not visible in this cut.

Solution types in the window: Orbital 46351, SB1 5573, AstroSpectroSB1 5286, OrbitalAlternative 2243, Pulsation 158, EclipsingBinary 139, SB1ScanAngleK1 66, AstroSpectroSB2 19, SB2 16, SB1ScanAngleK12 3, PulsationScanAngleK1 2, EclipsingSpectroSB1 1.

## 5. Epoch astrometry for 2098419251579450880

91 transit rows holding 910 individual epoch observations, spanning 1927 d (5.28 yr),
solution_id 2888461026632663040. Columns are the archive's own `EPOCH_ASTROMETRY` fields:
`obs_time_tcb`, `obs_time_bary_corr`, `scan_pos_angle`, `centroid_pos_al/ac`, `centroid_pos_error_al/ac`,
`parallax_factor_al/ac`, `colour_factor_al/ac`, `nu_eff_used_in_astrometry`, `used_by_agis_al/ac`,
`transit_acq_flags`, `transit_proc_flags`, `ccd_*` and the rest. No derived fit is included; the
positions and their errors are as delivered by the archive.

## Provenance

- Gaia archive TAP, `https://gea.esac.esa.int/tap-server/tap/sync`, 19 Dec 2026 14:03-14:09 IST:
  `gaiadr4.gaia_source`, `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0`,
  `gaiadr4.nss_two_body_orbit`.
- Gaia archive DataLink, `https://gea.esac.esa.int/data-server/data`, same date:
  `EPOCH_ASTROMETRY` and `EPOCH_PARAMETERS_RVS_SINGLE` for 2098419251579450880.
- SDSS DR18 SkyServer SQL for the spectrum search.
- Host list: `rk-3/results/exo/dr4/exo_wd_gentilefusillo2021.csv` on `instinct/dr4-exo-hosts`
  (Gentile Fusillo et al. 2021, MNRAS 508, 3877, `Pwd > 0.5`).

Gaia data are CC BY-NC 3.0 IGO; credit ESA/Gaia/DPAC. SDSS DR18: credit SDSS collaboration.
Nothing was written to `main`, and no existing file was modified.
