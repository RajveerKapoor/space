import json, sys
for f in sys.argv[1:]:
    try:
        s = json.load(open(f))
    except FileNotFoundError:
        print("missing", f); continue
    print(s['source_id'], 'thetaE', s['thetaE'][2], 'M', s['M'], 'DL', s['D_L_kpc'][2], 'fsG', s['fsG'][2],
          'G_lens', s['G_lens_if_MS'][1:4], 'G_blend', s['G_blend'][1:4] if s['G_blend'] else None,
          'P_MS', round(s['P_MS_allowed'], 3), 'Mallowed', s['M_MS_allowed'], 'Pdark>1.2', round(s['P_dark_and_M_gt_1p2'], 3),
          'Pdark>3', round(s['P_dark_and_M_gt_3'], 3), 'P>3', round(s['P_M_gt_3'], 3), 'ess', round(s['ess']))
