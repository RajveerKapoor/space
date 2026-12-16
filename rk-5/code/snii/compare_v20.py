"""Diagnostic: compare my TARDIS IIP models with Vogl+20's emulated best fits.

For every extracted Vogl+20 figure (extract_v20_fits.py) compute synthetic B, V,
I (where the curve covers the band) of
  * the observed spectrum (as plotted),
  * the Vogl+20 model as plotted  (= Theta_V20^2 * S_V20 * 10^(-0.4 A)).
Dereddening with E(B-V)_V20 gives the intrinsic model colours at T_ph(V20).
For my models (npz from iip_model.py) compute intrinsic colours vs T_ph, so the
two colour-temperature relations can be compared directly.

Also, given Theta_V20 (from their Theta/v table: Theta = (Theta/v) * v_ph,
for the 99em epochs and the 05cs epochs that have one), recover their surface
flux S_V20 in each band and compare with my S at the same T_ph
(interpolated in log T_ph between my models) ->
    r_code = Theta_mine/Theta_V20 = sqrt(S_V20/S_mine)   (per band).

usage: python -I compare_v20.py <v20ext_dir> <models_dir> [<models_dir> ...]
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from theta_fit import filters, vega, ccm89  # noqa: E402

KM_PER_MPC = 3.0856776e19
FILT = filters()
EBV_V20 = {'99em': 0.10, '05cs': 0.04}
CZ = {'99em': 770.0, '05cs': 463.0}
# Vogl+20 Theta/v [d/Mpc] for the tailored EPM (their Table; only 99em used here)
THETA_V = {('99em', 9): 1.46, ('99em', 14): 2.02, ('99em', 19): 2.56}
T_EXP_V20 = {('99em', 9): 9.67, ('99em', 14): 11.21, ('99em', 19): 22.00,
             ('05cs', 9): 14.67, ('05cs', 10): 16.12, ('05cs', 11): 15.33,
             ('05cs', 14): 16.11, ('05cs', 16): 19.40}


def synmag(lam, flam, band, vg, full=0.995):
    """Photon-counting synthetic Vega mag; None if the curve covers < `full` of the band throughput."""
    wl, tr = FILT[band]
    o = np.argsort(lam)
    lam, flam = np.asarray(lam)[o], np.asarray(flam)[o]
    inside = (wl >= lam.min()) & (wl <= lam.max())
    cov = np.trapezoid(tr * wl * inside, wl) / np.trapezoid(tr * wl, wl)
    if cov < full:
        return None, cov
    f = np.interp(wl, lam, flam, left=0, right=0)
    num = np.trapezoid(f * tr * wl, wl)
    vf = np.interp(wl, vg[0], vg[1])
    den = np.trapezoid(vf * tr * wl, wl)
    return -2.5 * np.log10(num / den) + 0.03, cov


def merge(d, tag):
    keys = sorted(k for k in d.files if k.startswith(tag) and k.endswith('_lam'))
    lam = np.concatenate([d[k] for k in keys])
    fl = np.concatenate([d[k.replace('_lam', '_flux')] for k in keys])
    o = np.argsort(lam)
    return lam[o], fl[o]


def my_models(dirs):
    out = []
    for dd in dirs:
        for f in sorted(glob.glob(str(Path(dd) / '*.npz'))):
            m = np.load(f)
            lam, L = m['lam'], m['Llam']
            o = np.argsort(lam)
            lam, L = lam[o], L[o]
            R = float(m['v_ph']) * 1e5 * float(m['t_exp']) * 86400.0
            S = L / (4 * np.pi * R ** 2)            # erg/s/cm2/A at the photosphere
            out.append(dict(file=Path(f).name, lam=lam, S=S, T=float(m['T_ph']), v=float(m['v_ph']),
                            t=float(m['t_exp']), n=float(m['n'])))
    return out


def main(v20dir, mdirs):
    vg = vega()
    rows = []
    mine = my_models(mdirs)
    print('== my models (intrinsic, unreddened, rest frame) ==')
    for m in mine:
        mags = {b: synmag(m['lam'], m['S'], b, vg)[0] for b in 'BVI'}
        m['mags'] = mags
        print(f"{m['file']:22s} T_ph={m['T']:6.0f} v_ph={m['v']:5.0f} t={m['t']:5.2f} "
              f"B-V={mags['B']-mags['V']:.3f} V-I={mags['V']-mags['I']:.3f}  "
              f"S_V(mag, Theta=1)={mags['V']:.2f}")
    print('== Vogl+20 plotted spectra ==')
    for f in sorted(glob.glob(str(Path(v20dir) / 'max_like_*.npz'))):
        d = np.load(f)
        stem = Path(f).stem
        sn, ep = stem.split('_')[2], int(stem.split('_')[3])
        leg = eval(str(d['legend']), {}, {})  # written by extract_v20_fits.py (our own file)
        T, v, n = leg['TARDIS']
        ebv, z = EBV_V20[sn], CZ[sn] / 2.99792458e5
        res = dict(fig=stem, T_ph=T, v_ph=v, n=n, t_exp=T_EXP_V20[(sn, ep)])
        for tag in ('obs', 'mod'):
            lam, fl = merge(d, tag)
            lam_rest = lam / (1 + z)
            A = 3.1 * ebv * ccm89(lam, 3.1)        # A_lambda; dust in the MW/host frame ~ observed frame
            fl0 = fl * 10 ** (0.4 * A)
            mg = {}
            for b in 'BVI':
                mg[b] = synmag(lam, fl, b, vg)[0]
                mg[b + '0'] = synmag(lam_rest, fl0, b, vg)[0]
            res[tag] = mg
        mo = res['mod']
        bv0 = None if mo['B0'] is None or mo['V0'] is None else mo['B0'] - mo['V0']
        vi0 = None if mo['V0'] is None or mo['I0'] is None else mo['V0'] - mo['I0']
        res['BV0_mod'], res['VI0_mod'] = bv0, vi0
        ob = res['obs']
        print(f"{stem:18s} T_ph={T:5.0f} v={v:5.0f} | model plotted B-V={fmt(mo['B'], mo['V'])} V-I={fmt(mo['V'], mo['I'])}"
              f" | obs B-V={fmt(ob['B'], ob['V'])} V-I={fmt(ob['V'], ob['I'])} | model intrinsic B-V={fmt(mo['B0'], mo['V0'])}"
              f" V-I={fmt(mo['V0'], mo['I0'])}")
        # code-level Theta comparison where Theta_V20 is known
        if (sn, ep) in THETA_V and len(mine) >= 1:
            th_v = THETA_V[(sn, ep)]
            theta_rad = th_v * v * 86400.0 / KM_PER_MPC       # Theta [rad] = (Theta/v)*v
            # S_V20 in band (mag at Theta=1, intrinsic): m_0 + 5 log10(Theta)
            SV20 = {b: (mo[b + '0'] + 5 * np.log10(theta_rad) if mo[b + '0'] is not None else None) for b in 'BVI'}
            cand = [m for m in mine if abs(m['t'] - T_EXP_V20[(sn, ep)]) < 0.05]
            res['S_V20_mag'] = SV20
            if len(cand) >= 1:
                Ts = np.array([m['T'] for m in cand])
                rr = {}
                for b in 'BVI':
                    if SV20[b] is None:
                        continue
                    ms = np.array([m['mags'][b] for m in cand])
                    if len(cand) >= 2:
                        o = np.argsort(Ts)
                        p = np.polyfit(np.log10(Ts[o]), ms[o], 1)
                        mT = np.polyval(p, np.log10(T))
                    else:
                        mT = ms[0]
                    rr[b] = 10 ** (0.2 * (mT - SV20[b]))     # sqrt(S_V20/S_mine)
                res['r_code'] = rr
                res['my_T_range'] = [float(Ts.min()), float(Ts.max())]
                print(f"   r_code=sqrt(S_V20/S_mine) at T_ph={T:.0f} from my T_ph {sorted(Ts.round())}: "
                      + ' '.join(f'{b}:{x:.3f}' for b, x in rr.items()))
        rows.append(res)
    Path('/home/user/space/rk-5/results/snii/compare_v20.json').write_text(json.dumps(rows, indent=1, default=float))


def fmt(a, b):
    return 'n/a ' if a is None or b is None else f'{a-b:.3f}'


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2:])
