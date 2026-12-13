# Gaia DR4 epoch data for 12 microlensing events

These include the 11 black-hole-mass-range dark lenses listed in the [RK-3 Gaia DR4 note](../rk-3/paper_dr4/dr4_bh_note.pdf) and OGLE-2015-BLG-0142. The nicknames refer to the lenses, while each Gaia DR4 source ID identifies the observed background source. Inclusion does not establish that a lens is a black hole.

Each HDF5 file contains `/timeseries/epoch_astrometry` (including the per-CCD along-scan measurements) and `/timeseries/epoch_photometry` (G, BP and RP, by field-of-view transit). The two source groups were copied from [Bhumi](https://bhumi.flatironinstitute.org/), which serves [Flatiron's ESA partner mirror](https://users.flatironinstitute.org/~gaia/), on 2026-12-13. Bhumi labels the downloads `Gaia DR4`. Column values, types, arrays, and metadata are preserved; no clipping or fitting was applied here. The original download URL and its SHA-256 are embedded in each file. The files are not original ESA DataLink exports.

| Lens | Gaia DR4 source ID | Local data | Bhumi download | Astrometry / photometry transits |
| --- | --- | --- | --- | ---: |
| Arawnisia | `1863548552693642496` | [GaiaDR4-ULENS-0263](6-GaiaDR4-ULENS-0263_1863548552693642496.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/1863548552693642496) | 125 / 122 |
| Yamisia | `4048864055145726976` | [GaiaDR4-ULENS-0371](5-GaiaDR4-ULENS-0371_4048864055145726976.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4048864055145726976) | 61 / 61 |
| Osirysia | `6727552728557265536` | [GaiaDR4-ULENS-0961](13-GaiaDR4-ULENS-0961_6727552728557265536.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/6727552728557265536) | 89 / 89 |
| Tuonysia | `4274948109837878528` | [GaiaDR4-ULENS-0851](11-GaiaDR4-ULENS-0851_4274948109837878528.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4274948109837878528) | 66 / 64 |
| Tartarysia | `4117363771228134400` | [GaiaDR4-ULENS-0148](1-GaiaDR4-ULENS-0148_4117363771228134400.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4117363771228134400) | 63 / 63 |
| Oyasia | `4061907492762646912` | [GaiaDR4-ULENS-0760](9-GaiaDR4-ULENS-0760_4061907492762646912.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4061907492762646912) | 81 / 81 |
| Erebysia | `5864390372320262144` | [GaiaDR4-ULENS-0559](7-GaiaDR4-ULENS-0559_5864390372320262144.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5864390372320262144) | 120 / 112 |
| Ereshkysia | `5866151549352731648` | [GaiaDR4-ULENS-0664](8-GaiaDR4-ULENS-0664_5866151549352731648.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5866151549352731648) | 159 / 154 |
| Hadysia | `5961538886031060480` | [GaiaDR4-ULENS-1052](14-GaiaDR4-ULENS-1052_5961538886031060480.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5961538886031060480) | 84 / 84 |
| Izanamisia | `4511290951726598656` | [GaiaDR4-ULENS-0826](10-GaiaDR4-ULENS-0826_4511290951726598656.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4511290951726598656) | 101 / 99 |
| Donnisia | `4258874624245218304` | [GaiaDR4-ULENS-0866](12-GaiaDR4-ULENS-0866_4258874624245218304.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4258874624245218304) | 97 / 97 |
| OGLE-2015-BLG-0142 | `4042386316815947648` | [HDF5 epoch tables](3-OGLE-2015-BLG-0142_4042386316815947648.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4042386316815947648) | 57 / 57 |

The event-to-source mapping was checked against [Gaia DR4 documentation, Table 15.7](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_ml/ssec_cu7var_ml_qa.html) and the [microlensing catalogue](https://www.astrouw.edu.pl/~wyrzykow/GaiaDR4/). For Gaia data and units, see the [DR4 data model](https://gea.esac.esa.int/archive/documentation/GDR4/). Keep source and transit IDs as exact 64-bit integers or strings.

Data credit: ESA/Gaia/DPAC. DPAC funding was provided by national institutions, in particular those participating in the Gaia Multilateral Agreement. Gaia data are distributed under the [CC BY-NC 3.0 IGO license](https://www.cosmos.esa.int/web/gaia-users/license). See the [DR4 citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/). This work used Bhumi, a Gaia data viewer at the Flatiron Institute, and the institute's Gaia DR4 mirror.
