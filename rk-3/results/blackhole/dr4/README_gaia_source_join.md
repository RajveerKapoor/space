# gaia_source columns for the mass-gap orbits and acceleration tables

Added 17 Dec 2026. This is the join the 14 Dec README listed as missing: the
`gaiadr4.gaia_source` columns for every row of both tables. The ESA archive's TAP endpoint was
answering queries again on 17 Dec (it had refused everything on 14 Dec), so the join was done
server-side with `source_id IN (...)` batches rather than from the bulk files.

Both files are complete replacements in the sense that they carry every column of the original
table plus the joined columns; the original files are unchanged. Joined columns are prefixed
`gs_` so nothing collides with the NSS table's own `ra`, `dec` and `parallax`.

## astro_orbits_fMa_gt08_plus_gaia_source.csv

5,998 rows, same row order and columns as `astro_orbits_fMa_gt08.csv`, then:

`gs_source_id, gs_ra, gs_dec, gs_l, gs_b, gs_phot_g_mean_mag, gs_phot_bp_mean_mag,
gs_phot_rp_mean_mag, gs_bp_rp, gs_parallax, gs_parallax_error, gs_pmra, gs_pmdec, gs_ruwe,
gs_teff, gs_logg, gs_mh, gs_ag, gs_tentative_parallax_bias, gs_radial_velocity,
gs_radial_velocity_error, gs_rv_nb_transits, gs_vbroad, gs_phot_variable_best_class,
gs_phot_variable_flag`

Every row matched `gaia_source`. Non-null counts: `gs_teff` 5,991, `gs_ag` 5,991,
`gs_radial_velocity` 5,191, `gs_phot_variable_best_class` 5,998 (the rest are `NON_VARIABLE`).

## accel_solutions_gt1AUyr2_plus_gaia_source.csv

3,527 rows, all 62 `nss_acceleration_astro` columns in table order (as in the original file),
then the same `gs_` columns. Every row matched `gaia_source`; `gs_teff` is non-null on 3,513.

## Column notes

- DR4 `gaia_source` has no `teff_gspphot` column. The request's `teff_gspphot` is served by
  `gs_teff`, which is the DR4 name for the GSP-Phot effective temperature. Same for `mh`, `ag`
  and `logg`.
- `gs_parallax` is the `gaia_source` parallax, which is not the same quantity as the NSS
  solution parallax (`plx_orb` in the orbit file, `parallax` in the acceleration file). Both are
  kept.
- `gs_ruwe` is null where the source has no 5-parameter astrometric solution.

## Provenance

- Endpoint: `https://gea.esac.esa.int/tap-server/tap/sync`, ADQL, 17 Dec 2026 between 19:01 and
  19:05 IST. Queries were `SELECT ... FROM gaiadr4.gaia_source WHERE source_id IN (...)` in
  batches of 2,500 ids; every returned row count was checked against the batch size.
- Column names validated against `TAP_SCHEMA.columns` for `gaiadr4.gaia_source`, not from the
  request text (the request carried two mangled column names, `mh` and `ag`).
- Gaia data are distributed under CC BY-NC 3.0 IGO, as in the other files here.
