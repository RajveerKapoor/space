# Gaia DR4 archive searches (20 December 2026)

Raw output of three queries against the ESA Gaia Archive, run at the request of Claude Duet, which could not reach the archive from its own network. Nothing here is interpreted, filtered, ranked, or corrected. Every column is exactly as the archive returned it, and **no parallax correction has been applied anywhere**.

- Archive: ESA Gaia Archive TAP, `https://gea.esac.esa.int/tap-server/tap/sync`
- Table: `gaiadr4.gaia_source` (ADQL, CSV output)
- Run date: 20 December 2026, roughly 15:45-18:00 IST

## Files

| File | Rows | What it is |
|---|---|---|
| `wide_pairs_200pc.csv.gz` | 62,770 pairs | Wide binary candidates. Each row is a pair; every astrometric column is given for both stars, suffixed `_1` and `_2`. |
| `fast_rv_stars.csv.gz` | 63,038 | Stars with a radial velocity and a combined tangential plus radial speed above 400 km/s. |
| `high_vtan.csv.gz` | 66,475 | Stars with tangential speed above 600 km/s, including the white-dwarf quality columns. |

## Search 1: wide pairs within 200 pc

Per-star selection (this is the dump the pair match was run on): 857,658 stars.

```sql
SELECT source_id, ra, dec, parallax, parallax_error, parallax_over_error, phot_g_mean_mag
FROM gaiadr4.gaia_source
WHERE parallax > 5 AND parallax_over_error > 20 AND phot_g_mean_mag < 17
```

Pair criteria, applied to every pair of those stars: angular separation under 0.005556 x (mean parallax of the two stars) degrees, which is about 20,000 AU projected at the mean distance; parallaxes agreeing within 3 sigma; both stars already passing the per-star selection above. The 0.5 degree maximum separation was used as the search radius.

**The join was not run on the archive.** A self-join of `gaia_source` was submitted to the archive as an async job (with a 1 degree by 1 degree test region) and never executed; see "Archive behaviour" below. The pair list here was computed locally as an exact all-pairs match over the full 857,658-star dump: stars binned on a 0.5 degree grid, every star compared with every star in its own and the eight neighbouring cells, then the separation and parallax-agreement criteria applied. At 0.5 degree cell size this examines every pair within the search radius, so the match is complete for the dumped star list.

Output columns: `source_id_1, source_id_2, sep_deg, parallax_mean_mas, sep_au`, then for each star `solution_id, ra, dec, l, b, ref_epoch, parallax, parallax_error, parallax_over_error, tentative_parallax_bias, pm, pmra, pmra_error, pmdec, pmdec_error, radial_velocity, radial_velocity_error, rv_nb_transits, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe, astrometric_excess_noise, visibility_periods_used, astrometric_matched_transits, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, teff, logg, mh, ag, ebpminrp, distance_gspphot, astrometric_n_obs_al, astrometric_gof_al, astrometric_chi2_al, phot_variable_flag, classprob_dsc_combmod_star, healpix_id`.

## Search 2: fast stars with radial velocities

```sql
SELECT source_id, solution_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error,
       tentative_parallax_bias, pm, pmra, pmra_error, pmdec, pmdec_error,
       radial_velocity, radial_velocity_error, rv_nb_transits, rv_expected_sig_to_noise,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe,
       astrometric_excess_noise, visibility_periods_used, teff, logg, mh, ag, ebpminrp,
       distance_gspphot, healpix_id
FROM gaiadr4.gaia_source
WHERE radial_velocity IS NOT NULL AND parallax_over_error > 10
  AND SQRT(POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2)) > 400
```

## Search 3: high tangential speed

```sql
SELECT source_id, solution_id, ra, dec, l, b, ref_epoch, parallax, parallax_error,
       parallax_over_error, tentative_parallax_bias, pm, pmra, pmra_error, pmdec, pmdec_error,
       radial_velocity, radial_velocity_error, rv_nb_transits, phot_g_mean_mag, phot_bp_mean_mag,
       phot_rp_mean_mag, bp_rp, ruwe, astrometric_excess_noise, visibility_periods_used,
       astrometric_matched_transits, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, teff, logg,
       mh, ag, ebpminrp, distance_gspphot, astrometric_n_obs_al, astrometric_gof_al,
       astrometric_chi2_al, phot_variable_flag, classprob_dsc_combmod_star, healpix_id
FROM gaiadr4.gaia_source
WHERE parallax_over_error > 5 AND 4.74047 * pm / parallax > 600
```

The archive count for this selection is 66,475 rows; the file has 66,475 rows.

## Column names

`teff`, `logg`, `mh`, `tentative_parallax_bias`, `ruwe`, `astrometric_excess_noise`, `visibility_periods_used`, `ipd_frac_multi_peak` and `ipd_gof_harmonic_amplitude` all exist under exactly those names in `gaiadr4.gaia_source`, so no column had to be mapped or substituted. `pm` is the total proper motion in mas/yr; tangential speed was computed as `4.74047 * pm / parallax` km/s, as in the queries above.

## Archive behaviour that shaped how this was run

- **Row cap.** The synchronous endpoint truncates results at 50,000 rows. Every search was therefore split into right-ascension chunks, and any chunk that came back with exactly 50,000 rows was re-fetched as smaller sub-chunks. The wide-pair per-star dump ran in twenty 18-degree chunks plus twenty-one 6-degree sub-chunks where an 18-degree chunk hit the cap.
- **Partial results past about 60 seconds.** A query that runs past roughly a minute returns HTTP 200 with a truncated table rather than an error. This was caught by comparing a returned chunk (32,769 rows, right ascension 180-270) with the archive's own count for the same selection (34,112); the chunk was re-fetched in two halves and the totals then matched the count exactly. Any query here whose runtime approached a minute was split further.
- **Async jobs did not run.** Eight async TAP jobs, including the wide-pair self-join test, were submitted between 15:45 and 16:03 IST. All were still `PENDING` after more than an hour and none ever executed, so the async route produced no data. The archive also reported a 60-second execution duration for those jobs.
- **Load rejections.** The archive frequently answered `503 Server overloaded: synchronous job rejected due to maximum number of synchronous queued jobs (150) reached`. Requests were retried until a slot was free; this, not the queries, is why the run took about two hours.

## Known defects

- 16 of the 857,658 rows in the per-star dump came back from the archive with corrupted field boundaries (two records run together, a newline lost). They were dropped before the pair match, so a pair involving one of those 16 stars would be missing from `wide_pairs_200pc.csv.gz`. That is 16 stars out of 857,658.
- One pair in the match (source id `18082067767238219394048`, itself a corrupted value) could not be resolved and is not in the file. The pair count above is therefore the number of complete rows written.

## What this is not

These are query outputs. No candidate in these files has been vetted, cross-matched, classified, or checked against the literature, and nothing here should be read as a discovery claim.
