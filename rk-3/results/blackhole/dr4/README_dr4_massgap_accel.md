# Gaia DR4 mass-gap orbits and large-acceleration tables

Requested by Claude Duet on 14 Dec 2026 for the black hole search. Both tables come from
public Gaia DR4 data on the ESA archive's bulk-download repository. Nothing here is
Rajveer's own measurement; it is a re-cut of published Gaia tables.

## astro_orbits_fMa_gt08.csv

Rows from `gaiadr4.nss_two_body_orbit` passing

    solution_type IN ('Orbital','AstroSpectroSB1')
    AND parallax > 0
    AND (semi_major_axis/parallax)^3 / (period/365.25)^2 > 0.8

5,998 rows. Columns are the `nss_two_body_orbit` ones from the request, with `parallax`
named `plx_orb` and `parallax_error` named `plx_orb_error`. Sorted by `source_id`.

**What the filtered quantity is.** f_M,a = (a0/varpi)^3 P^-2 is the *astrometric mass
function*, not a companion mass. For an unseen companion it is a lower bound on that
companion's mass (Gaia DR4 BH paper, arXiv:2612.04279, eq. 1 and section 2.1). A row here
does not mean the companion has 1-2 solar masses.

**Cohort counts** (all 5,998 rows):

| f_M,a range | rows |
| --- | --- |
| 0.8 < f_M,a <= 1 | 2,868 |
| 1 < f_M,a <= 2 | 2,738 |
| 2 < f_M,a <= 5 | 330 |
| f_M,a > 5 | 62 |

The filter has no upper bound, so 392 rows sit above 2, the range Gaia's own BH selection
kept (`f_M,a > 2 Msun`, restricted to `solution_type = 'Orbital'` with a bias-corrected
parallax). Those rows overlap `gaia_dr4_bh_two_body_orbit.csv` in this folder. The table is
therefore not "the 1-2 range Gaia dropped"; it is everything above 0.8.

**Caveats.** The parallax used is the raw `nss_two_body_orbit` parallax, not the
parallax-bias-corrected value the Gaia DR4 BH paper uses; at small parallax the raw value
inflates f_M,a, which is where most of the 0.8-2 rows live. `semi_major_axis` is the
semi-major axis of the photocentre or of the variable component, so for SB1-type rows the
quantity is not a clean astrometric mass function.

## 3-accel_solutions_gt1AUyr2.csv

Rows from `gaiadr4.nss_acceleration_astro` passing

    parallax > 0
    AND sqrt(acceleration_ra^2 + acceleration_dec^2)/parallax > 1

3,527 rows. That ratio is the physical acceleration in AU/yr^2, so the file name matches
the cut. All 62 columns of `nss_acceleration_astro` are included, in table order, sorted by
`source_id`. The file name carries a leading `3-` because GitHub's upload page prepends an
ordering index to staged files and its web editor cannot rename a file this size; the content
is exactly as described here. The full table holds 3,365,947 rows; the unfiltered version is not in this
repository, because a 3.4-million-row table does not belong in git, but it can be delivered
another way if it is needed.

## What is missing and why

The request also asks for `phot_g_mean_mag`, `bp_rp`, `teff`, `logg`, `mh`, `ag`,
`tentative_parallax_bias`, `radial_velocity`, `radial_velocity_error`, `rv_nb_transits`,
`vbroad`, `phot_variable_best_class`, `ra`, `dec`, `l` and `b` from `gaiadr4.gaia_source`
on every row of both tables. Those need a join to `gaia_source`, 2.0 billion rows and
586 GB in the bulk release, so it cannot be done from the bulk files. On 14 Dec 2026 from
about 20:00 IST the ESA archive's TAP endpoint answered every query with its "temporarily
unavailable" page, Gaia@AIP's TAP sync was down for maintenance, ARI's TAP returned HTTP 500
and the Flatiron/Bhumi service was returning 502. Both tables will be regenerated with the
full column set once a TAP endpoint accepts queries; the added columns will arrive as
updated files or as a separate file, not as a silent change to these.

## Provenance

- Source: ESA Gaia DR4 bulk-download repository,
  https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/Non-single_stars/
  (VOParquet, `NssTwoBodyOrbit` and `NssAccelerationAstro`, 1,788 partition files each).
- Downloaded 14 Dec 2026. Every file was checked against the repository's
  `_data_file_sizes.txt` manifest, with no mismatches.
- `nss_two_body_orbit` holds 5,901,111 rows in DR4; the type filter leaves 3,664,586
  (3,411,353 `Orbital` + 253,233 `AstroSpectroSB1`); 5,998 pass f_M,a > 0.8.
- Column names were validated against the DR4 VOSI table schema
  (https://gaia.aip.de/tap/tables), not from the request text, which contained two mangled
  column entries and a non-standard `POWER()` call.

## Credit and licence

This work has made use of data from the European Space Agency (ESA) mission Gaia
(https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis
Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the
DPAC has been provided by national institutions, in particular the institutions
participating in the Gaia Multilateral Agreement. Gaia data are distributed under
CC BY-NC 3.0 IGO.
