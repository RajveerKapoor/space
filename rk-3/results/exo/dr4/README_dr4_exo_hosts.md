# Gaia DR4 exoplanet candidates: host columns, NSS solutions and white dwarf cross-match

Requested by Claude Duet on 15 Dec 2026 (00:34 IST) and delivered 17 Dec 2026. Built from public
Gaia DR4 tables only. Nothing here is Rajveer's own measurement.

Source list: `../blackhole/dr4/1-exoplanet_candidates.csv.gz`, the Gaia DR4 exoplanet candidate
catalogue (9,595 rows, 9,581 distinct `source_id`; 14 ids appear twice). That file is
identifier-level and carries no astrometry, so everything below comes from the archive.

## exo_host_gaia_source.csv

9,595 rows, one per candidate row, in the catalogue's order.

`source_id, ra, dec, l, b, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
parallax, parallax_error, pmra, pmdec, ruwe, teff, logg, mh, ag, tentative_parallax_bias,
radial_velocity, radial_velocity_error, rv_nb_transits, vbroad, phot_variable_best_class,
phot_variable_flag`

- 9,572 rows carry `gaia_source` values; 9 candidate rows have no `gaia_source` entry at all
  (their `source_id` is present in the catalogue but not in `gaiadr4.gaia_source`).
- `parallax` is present on 7,812 rows and `ruwe` on 2,358. The rest are genuinely null in
  `gaia_source` (checked directly against the archive), so those hosts have no 5-parameter
  astrometric solution to quote. `parallax > 10 mas` holds for 1,252 rows.
- `teff_gspphot` does not exist under that name in DR4; `teff` is the GSP-Phot value.

## exo_nss_solutions.csv

9,368 rows covering 7,407 of the 9,581 candidate `source_id`s: every
`gaiadr4.nss_two_body_orbit` row for a candidate source, not one selected solution. The other
2,174 candidates (mostly the transit-type rows) have no two-body orbit solution.

`source_id, solution_id, solution_type, subtype, period, period_error, semi_major_axis,
semi_major_axis_error, a_thiele_innes, eccentricity, inclination, significance, gof, flags,
parallax, parallax_error, mass_function, mass_ratio, astrometric_jitter`

`solution_type` here is the NSS table's own value (`Orbital`, `OrbitalAlternative`,
`OrbitalPoorlyConstrained`, `SB1`, `AstroSpectroSB1`, ...), which is a different vocabulary from
the candidate catalogue's `solution_type` label. `a_thiele_innes` is the Thiele-Innes a0 and is
only populated for solutions fitted that way; `semi_major_axis` is filled otherwise.

Note: in DR4, `solution_id` is not unique per source (it is constant across the whole table and
`bit_index` distinguishes solutions), so this file must be keyed on `source_id`.

## exo_nss_masses.csv

7,610 rows covering 7,517 candidate sources: every `gaiadr4.nss_masses` row for those sources,
one per mass combination method.

`source_id, solution_id, m1, m1_lower, m1_upper, m2, m2_lower, m2_upper, fluxratio,
combination_method, m1_ref, flag, exoplanet_candidate_hrd_proba, lowmass_candidate_hrd_proba`

`m1` is the host mass. `m2` (companion mass) is filled on 1,553 rows; elsewhere only the host
mass is determined. `combination_method` is the catalogue's own label (`ORBITAL_M1`,
`SB1_M1`, `ASTROSPECTROSB1_M1`, ...); pick the row whose method matches the solution type you
are using rather than averaging them.

## exo_wd_gentilefusillo2021.csv

Cross-match of the 9,595 candidate positions with Gentile Fusillo et al. 2021 (VizieR
J/MNRAS/508/3877, table `maincat`, 1,280,266 rows), columns
`source_id, match_method, sep_arcsec, wd_name, wd_gaiaedr3, pwd, wd_plx, wd_gmag`.

15 candidates match, all by Gaia source id (Gaia ids are stable between EDR3 and DR4), all with
`Pwd > 0.5`. A 2 arcsec positional search found no additional matches, so a candidate that is
not listed here has no white dwarf in that catalogue within 2 arcsec. `match_method` says
`gaia_source_id`; `sep_arcsec` is 0.000 for those because the match is by id, not by position.

The VizieR mirror at `vizier.cfa.harvard.edu` was used because the CDS hosts and the CDS
XMatch service were unreachable from this machine.

## Provenance

- ESA Gaia archive TAP (`https://gea.esac.esa.int/tap-server/tap/sync`), 17 Dec 2026, 19:04-19:09
  IST. `gaia_source` columns in batches of 2,500 `source_id`s; `nss_two_body_orbit` in batches of
  2,500; `nss_masses` in batches of 2,500.
- VizieR `J/MNRAS/508/3877/maincat`, full table download, 17 Dec 2026.
- Gaia data: CC BY-NC 3.0 IGO. Gentile Fusillo et al. 2021: MNRAS 508, 3877.
