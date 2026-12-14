"""One-line-per-branch summary of candidate_audit JSON files."""
import glob
import json
import sys

names = {4511290951726598656: 'Izanamisia', 4055680099471023616: 'Velysia', 5254312773454650880: 'Anubysia',
         5968055622725412736: 'Acherysia', 5958235373313851904: 'Nyxia', 1863548552693642496: 'Arawnisia',
         4056592213195572736: 'Asphodelysia', 5864390372320262144: 'Erebysia', 4258874624245218304: 'Donnisia',
         4274948109837878528: 'Tuonysia', 4042386316815947648: 'OB150142', 4117363771228134400: 'Tartarysia',
         4048864055145726976: 'Yamisia', 4061907492762646912: 'Oyasia', 5866151549352731648: 'Ereshkysia',
         5961538886031060480: 'Hadysia', 6727552728557265536: 'Osirysia', 4090441747947769856: 'Balorysia',
         4089281071809783424: 'Hecatysia'}
files = sys.argv[1:] or sorted(glob.glob('*.json'))
for f in files:
    s = json.load(open(f))
    sid = s['source_id']
    g = s['gaia']
    print(f"== {names.get(sid, sid)} {sid}  G={s['g']:.2f} n={s['n_astro']} excess={s['excess']:.2f} | Gaia thetaE {g['thetaE']:.2f}+-{g['thetaE_err']:.2f} tE {g['tE']:.0f} u0 {g['u0']:+.2f} | branch prob {s.get('branch_prob')} (phot only {s.get('branch_prob_phot_only')})")
    for tag in ('p', 'm'):
        b = s.get(tag, {})
        if 'error' in b or not b:
            print(f"  {tag}: {b.get('error')}")
            continue
        P, A, Jn = b['phot'], b['astro_map'], b['joint']
        print(f"  {tag}: tE {P['tE'][1]:.0f} u0 {P['u0'][1]:+.3f} piE {P['piE'][1]:.3f} [{P['piE'][0]:.3f},{P['piE'][2]:.3f}] fsG {P['fsG_map']:.2f} chi2ph {P['chi2_map']:.1f} | "
              f"thetaE {A['thetaE']:.2f}+-{A['thetaE_err']:.2f} (t {A['thetaE_t']:.2f}, loo [{A['loo_min']:.2f},{A['loo_max']:.2f}], bshift {A['thetaE_blendshift']:.2f}+-{A['thetaE_blendshift_err']:.2f}) "
              f"z_phys {A['z_phys']:.1f} z_best {A['z_rot_best']:.1f}@{A['phi_rot_best']:.0f} resid {A['z_rot_resid_rms']:.2f} dir_spread {P['alpha_spread_deg'][0]:.0f}..{P['alpha_spread_deg'][2]:.0f} | "
              f"joint M {Jn['M'][1]:.2f}-{Jn['M'][2]:.2f}-{Jn['M'][3]:.2f} P(M>3) {Jn['P_M_gt3']:.3f} ess {Jn['ess']:.0f} pen {Jn['phot_penalty']:.1f}")
