# Observing request: transit of the planet candidate LP 409-42.01 — TONIGHT, 2026-12-03

**Goal.** Detect, or rule out, a 0.24–0.34 % transit of a 1.6-Earth-radius planet candidate in the habitable zone of
the M dwarf LP 409-42 at the time predicted from TESS. Either outcome is useful: a detection on the target at
the right time and depth is the step towards confirming it; a clean flat light curve over the full window removes
it as a false alarm.

## Target

| | |
|---|---|
| Names | LP 409-42 = TIC 306404119 = Gaia DR3 93008311364433280 |
| Position (ICRS, epoch 2026.9) | **RA 02:10:14.43, Dec +19:12:40.6** (J2000 catalogue position 02:10:13.9 +19:12:40; proper motion +270, +20 mas/yr) |
| Brightness | Gaia G = 13.97, TESS T = 12.68, BP−RP = 2.84 (red M dwarf, ~3,260 K) |
| Field | Uncrowded: no star brighter than G = 17.5 within 55″; the nearest (G = 20.4 and 18.8) are 34″ and 38″ away |

## Transit (UTC, 2026-12-03)

| | |
|---|---|
| Mid-transit | **20:14 ± 25 min (1σ)** |
| Duration | 1.73 h (ingress ~19:22, egress ~21:06 if on time) |
| Depth | 2,400–3,400 ppm (2.6–3.7 mmag) |
| **Requested block** | **18:35–21:55 UTC (3.3 h)**. This covers the whole transit with ≥ 20 min of baseline on each side for timing within ±1σ, and most of it out to ±1.5σ. If 4.4 h is affordable, 18:00–22:25 covers ±2σ. |

## Where

Anywhere in **Europe, the Mediterranean or the Middle East** (fully dark by 18:35 UTC; target 48–79° up, airmass
1.02–1.35). Second choice: **Canary Islands** (start at 19:00 when the Sun is at −12°; target 47–81° up). Third:
**SAAO** (target only 31–38° up, airmass 1.6–1.9). Not observable from the Americas or Australia tonight.

| Site | Target meridian crossing (UTC) | Altitude during block |
|---|---|---|
| Calar Alto, Spain | 21:31 | 48–72° |
| Haute-Provence, France | 20:58 | 51–65° |
| Asiago, Italy | 20:34 | 54–63° |
| Skinakas, Crete | 19:41 | 57–74° |
| Wise, Israel | 19:02 | 49–79° |
| Teide, Canary Islands | 22:26 (after the block) | 37–78° |

## Telescope and set-up

- **Aperture: 1 m or larger** (expected SNR ≈ 7 per transit). A 0.4 m gives SNR ≈ 4, which cannot decide either
  way, so please do not spend the time on a 0.4 m tonight.
- **Filter:** i′ (or z′, or Cousins I). One filter for the whole run.
- **Exposures:** 30–120 s, slightly defocused so the target's peak stays below ~50 % of saturation. Keep the
  exposure time fixed.
- **Guiding:** keep the target on the same pixels all night (auto-guiding or re-centring).
- **Meridian flip:** in Europe the target crosses the meridian during the transit. Prefer a telescope that can
  track through the meridian (fork or alt-az mount, or an equatorial mount with enough past-meridian tracking).
  If a flip is unavoidable, do it as far from 19:20–21:10 as possible and **record the exact time**.
- **Comparison stars:** the field of view should include several stars of similar brightness (G ≈ 12–15),
  preferably red ones.

## What to send back

- All raw science frames, plus the bias, dark and flat calibration frames (or the calibrated frames).
- FITS headers with the exposure start time in UTC (or mid-time), the exposure time, filter, and the
  observatory's name and coordinates.
- A short log: weather, seeing, any interruptions, and the meridian-flip time if any.

The data will be reduced with differential aperture photometry and fitted with a transit model at the predicted
time; the result goes into the planet paper.

**Backup dates** if tonight fails (weather or scheduling): **2026-12-25, mid-transit 07:52 ± 25 min UTC**, from
Hawaii (block 06:15–09:28 UTC, 2 m telescope preferred). There is no other good window this season.
