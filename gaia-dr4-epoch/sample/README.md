# Gaia DR4 epoch data: 45-source microlensing sample

Gaia DR4 epoch astrometry and epoch photometry for 45 microlensing sources, one HDF5 file per source.
Each file holds only the two raw epoch tables, `/timeseries/epoch_astrometry` (including the per-CCD
along-scan measurements) and `/timeseries/epoch_photometry` (G, BP and RP, by field-of-view transit).

The two source groups were copied from [Bhumi](https://bhumi.flatironinstitute.org/), which serves
[Flatiron's ESA partner mirror](https://users.flatironinstitute.org/~gaia/), on 2026-12-13. Bhumi labels the
downloads `Gaia DR4`. Column values, types, arrays, and metadata are preserved; no clipping or fitting was
applied here. The original download URL and its SHA-256 are embedded in each file. The files are not
original ESA DataLink exports.

The 45 source IDs come from the Gaia DR4 microlensing event table used in the RK-3 analysis,
[`rk-3/results/blackhole/dr4/vari_microlensing.csv`](../../rk-3/results/blackhole/dr4/vari_microlensing.csv),
not from the Gaia DR4 note, which covers the eleven black-hole-range lenses in the parent folder. Inclusion
| # | Gaia DR4 source ID | Local data | Bhumi download | Astrometry / photometry transits |
| ---: | --- | --- | --- | ---: |
| 1 | `1820995150648775040` | [2-1820995150648775040.h5](2-1820995150648775040.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/1820995150648775040) | 112 / 109 |
| 2 | `2929944672635931264` | [3-2929944672635931264.h5](3-2929944672635931264.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/2929944672635931264) | 170 / 168 |
| 3 | `4037665327298357120` | [4-4037665327298357120.h5](4-4037665327298357120.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4037665327298357120) | 50 / 50 |
| 4 | `4040709973745011712` | [5-4040709973745011712.h5](5-4040709973745011712.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4040709973745011712) | 79 / 78 |
| 5 | `4041207399653837312` | [6-4041207399653837312.h5](6-4041207399653837312.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4041207399653837312) | 50 / 48 |
| 6 | `4042375841302532608` | [7-4042375841302532608.h5](7-4042375841302532608.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4042375841302532608) | 77 / 77 |
| 7 | `4042534338400120704` | [8-4042534338400120704.h5](8-4042534338400120704.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4042534338400120704) | 70 / 69 |
| 8 | `4042599832412015360` | [9-4042599832412015360.h5](9-4042599832412015360.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4042599832412015360) | 80 / 80 |
| 9 | `4043405529565027072` | [10-4043405529565027072.h5](10-4043405529565027072.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4043405529565027072) | 87 / 84 |
| 10 | `4043432227076366592` | [11-4043432227076366592.h5](11-4043432227076366592.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4043432227076366592) | 64 / 64 |
| 11 | `4043708582491325184` | [12-4043708582491325184.h5](12-4043708582491325184.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4043708582491325184) | 92 / 92 |
| 12 | `4043988927861984256` | [13-4043988927861984256.h5](13-4043988927861984256.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4043988927861984256) | 76 / 75 |
| 13 | `4047445345791704576` | [14-4047445345791704576.h5](14-4047445345791704576.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4047445345791704576) | 77 / 77 |
| 14 | `4056059813176054912` | [15-4056059813176054912.h5](15-4056059813176054912.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4056059813176054912) | 77 / 75 |
| 15 | `4056581080471475456` | [16-4056581080471475456.h5](16-4056581080471475456.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4056581080471475456) | 68 / 68 |
| 16 | `4061275548455342080` | [17-4061275548455342080.h5](17-4061275548455342080.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4061275548455342080) | 45 / 45 |
| 17 | `4064087622446977920` | [18-4064087622446977920.h5](18-4064087622446977920.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4064087622446977920) | 62 / 62 |
| 18 | `4066822859489502336` | [19-4066822859489502336.h5](19-4066822859489502336.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4066822859489502336) | 53 / 53 |
| 19 | `4068325067250573056` | [20-4068325067250573056.h5](20-4068325067250573056.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4068325067250573056) | 65 / 65 |
| 20 | `4068509377297713408` | [21-4068509377297713408.h5](21-4068509377297713408.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4068509377297713408) | 72 / 72 |
| 21 | `4077870928506004096` | [22-4077870928506004096.h5](22-4077870928506004096.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4077870928506004096) | 67 / 67 |
| 22 | `4090441747947769856` | [23-4090441747947769856.h5](23-4090441747947769856.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4090441747947769856) | 67 / 65 |
| 23 | `4090664875897133440` | [24-4090664875897133440.h5](24-4090664875897133440.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4090664875897133440) | 62 / 61 |
| 24 | `4094531480220106240` | [25-4094531480220106240.h5](25-4094531480220106240.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4094531480220106240) | 84 / 84 |
| 25 | `4101936454863286528` | [26-4101936454863286528.h5](26-4101936454863286528.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4101936454863286528) | 50 / 50 |
| 26 | `4102798575018377600` | [27-4102798575018377600.h5](27-4102798575018377600.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4102798575018377600) | 65 / 60 |
| 27 | `4116911455290059520` | [28-4116911455290059520.h5](28-4116911455290059520.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4116911455290059520) | 68 / 68 |
| 28 | `4122592391348316160` | [29-4122592391348316160.h5](29-4122592391348316160.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4122592391348316160) | 63 / 63 |
| 29 | `4205630537481116800` | [30-4205630537481116800.h5](30-4205630537481116800.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4205630537481116800) | 101 / 100 |
| 30 | `4205736017534832896` | [31-4205736017534832896.h5](31-4205736017534832896.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4205736017534832896) | 94 / 93 |
| 31 | `4254983555662524288` | [32-4254983555662524288.h5](32-4254983555662524288.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4254983555662524288) | 76 / 76 |
| 32 | `4286808786609109248` | [33-4286808786609109248.h5](33-4286808786609109248.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4286808786609109248) | 99 / 99 |
| 33 | `4288641363257025664` | [34-4288641363257025664.h5](34-4288641363257025664.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/4288641363257025664) | 105 / 105 |
| 34 | `5835099485607694848` | [35-5835099485607694848.h5](35-5835099485607694848.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5835099485607694848) | 104 / 96 |
| 35 | `5835210158327850624` | [36-5835210158327850624.h5](36-5835210158327850624.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5835210158327850624) | 98 / 90 |
| 36 | `5844150317358889472` | [37-5844150317358889472.h5](37-5844150317358889472.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5844150317358889472) | 113 / 105 |
| 37 | `5847323477883945472` | [38-5847323477883945472.h5](38-5847323477883945472.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5847323477883945472) | 111 / 107 |
| 38 | `5860179620698137600` | [39-5860179620698137600.h5](39-5860179620698137600.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5860179620698137600) | 109 / 102 |
| 39 | `5864320239699873280` | [40-5864320239699873280.h5](40-5864320239699873280.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5864320239699873280) | 122 / 115 |
| 40 | `5875135933776457472` | [41-5875135933776457472.h5](41-5875135933776457472.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5875135933776457472) | 134 / 132 |
| 41 | `5882451358234169984` | [42-5882451358234169984.h5](42-5882451358234169984.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5882451358234169984) | 96 / 92 |
| 42 | `5892248423489188352` | [43-5892248423489188352.h5](43-5892248423489188352.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5892248423489188352) | 136 / 132 |
| 43 | `5948442053272048128` | [44-5948442053272048128.h5](44-5948442053272048128.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5948442053272048128) | 87 / 87 |
| 44 | `5952143563517395072` | [45-5952143563517395072.h5](45-5952143563517395072.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/5952143563517395072) | 76 / 76 |
| 45 | `6059816980526317568` | [46-6059816980526317568.h5](46-6059816980526317568.h5) | [HDF5](https://bhumi.flatironinstitute.org/dr4/api/download/6059816980526317568) | 127 / 117 |
For Gaia data and units, see the [DR4 data model](https://gea.esac.esa.int/archive/documentation/GDR4/).
Keep source and transit IDs as exact 64-bit integers or strings.

Data credit: ESA/Gaia/DPAC. DPAC funding was provided by national institutions, in particular those
participating in the Gaia Multilateral Agreement. Gaia data are distributed under the
[CC BY-NC 3.0 IGO license](https://www.cosmos.esa.int/web/gaia-users/license). See the
[DR4 citation instructions](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/).
This work used Bhumi, a Gaia data viewer at the Flatiron Institute, and the institute's Gaia DR4 mirror.
