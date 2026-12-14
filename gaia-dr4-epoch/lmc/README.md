# Gaia DR4 epoch data for two LMC microlensing events

Two Gaia DR4 microlensing events toward the Large Magellanic Cloud. Each HDF5 file holds only the two raw
epoch tables, `/timeseries/epoch_astrometry` (including the per-CCD along-scan measurements) and
`/timeseries/epoch_photometry` (G, BP and RP, by field-of-view transit).

The two source groups were copied from [Bhumi](https://bhumi.flatironinstitute.org/), which serves
[Flatiron's ESA partner mirror](https://users.flatironinstitute.org/~gaia/), on 2026-12-14. Bhumi labels the
downloads `Gaia DR4`. Column values, types, arrays, and metadata are preserved; no clipping or fitting was
applied here. The original download URL and its SHA-256 are embedded in each file. The files are not
original ESA DataLink exports.

Source identities are from the [Gaia DR4 microlensing catalogue](https://www.astrouw.edu.pl/~wyrzykow/GaiaDR4/)
(Wyrzykowski et al. 2026, in preparation): each ID below is the Gaia DR4 source behind the named event.
Both events are ordinary microlensing events: the catalogue reports no measured lens mass and does not list
either one as a dark-lens candidate.

| Event | Other names | Gaia DR4 source ID | Local data | Bhumi download | Astrometry / photometry transits |
| --- | --- | --- | --- | --- | ---: |
| GaiaDR4-ULENS-0220 | Gaia18cta; OGLE-LMC-15; LMC516.29.8037 | `4658033972597166208` | [1-GaiaDR4-ULENS-0220](1-GaiaDR4-ULENS-0220_4658033972597166208.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4658033972597166208) | 80 / 74 |
| GaiaDR4-ULENS-1106 | Gaia19eie | `4651390761991393536` | [2-GaiaDR4-ULENS-1106](2-GaiaDR4-ULENS-1106_4651390761991393536.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4651390761991393536) | 90 / 83 |

Epoch times are days since J2010.0 (JD 2455197.5, TCB), as recorded in each file's `time_convention`
attribute. Keep source and transit IDs as exact 64-bit integers or strings. For Gaia data and units, see the
[DR4 data model](https://gea.esac.esa.int/archive/documentation/GDR4/).

Data credit: ESA/Gaia/DPAC. DPAC funding was provided by national institutions, in particular those
participating in the Gaia Multilateral Agreement. Gaia data are distributed under the
[CC BY-NC 3.0 IGO license](https://www.cosmos.esa.int/web/gaia-users/license). See the
[DR4 citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/).
This work used Bhumi, a Gaia data viewer at the Flatiron Institute, and the institute's Gaia DR4 mirror.
