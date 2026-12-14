import json, sys
for f in sys.argv[1:]:
    s = json.load(open(f)); g = s['gaia']
    print(f"== {s['source_id']} G={s['g']:.2f} n={s['n_astro']} exc={s['excess']:.2f} datasets={s.get('datasets')} | Gaia thetaE {g['thetaE']:.2f}+-{g['thetaE_err']:.2f} | bp {s.get('branch_prob')}")
    for tag in 'pm':
        b = s[tag]
        if 'error' in b: print(' ', tag, b['error']); continue
        P, A, J = b['phot'], b['astro_map'], b['joint']
        r = lambda v: [round(x, 3) for x in v]
        print(f"  {tag}: tE {P['tE'][1]:.1f} u0 {P['u0'][1]:+.4f} piE {r(P['piE'])} fsG {P['fsG_map']:.2f} chi2 {P['chi2_map']:.1f}/{P['npts']} | thetaE {A['thetaE']:.2f}+-{A['thetaE_err']:.2f} t {A['thetaE_t']:.2f} loo [{A['loo_min']:.2f},{A['loo_max']:.2f}] bshift {A['thetaE_blendshift']:.2f}+-{A['thetaE_blendshift_err']:.2f} zphys {A['z_phys']:.1f} best {A['z_rot_best']:.1f}@{A['phi_rot_best']:.0f} resid {A['z_rot_resid_rms']:.2f}")
        print(f"      joint: thetaE {r(J['thetaE'])} piE {r(J['piE'])} M {r(J['M'])} P>2 {J['P_M_gt2']:.3f} P>3 {J['P_M_gt3']:.3f} ess {J['ess']:.0f} pen {J['phot_penalty']:.1f}")
