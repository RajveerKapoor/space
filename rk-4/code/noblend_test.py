"""Blended versus unblended parallax models on Gaia DR4 G, BP and RP epoch photometry.

The catalogue's parallax model (paczynski2) has no blend flux. For a blended event this biases pi_E, and with it
the mass from theta_E. This script fits both models (each band with its own source flux; the blended model also with
its own blend flux), with the errors of each band rescaled at the blended best fit, for both u0 signs.

usage: python noblend_test.py out.json source_id
"""
import json
import sys

import numpy as np
from scipy.optimize import least_squares

import common as C
import joint_fit as J
import ulens as U


def main(out, sid):
    path = C.epoch_files()[sid]
    row = C.ml_table().loc[sid]
    a = U.load_astrometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    t0par = row.t0par
    bands = {"G": U.load_photometry(path), "BP": U.load_photometry_band(path, "bp"),
             "RP": U.load_photometry_band(path, "rp")}
    sets = [J.DS(k, v["t"], v["f"], v["fe"], U.Geometry(v["t"], ra, dec, t0par)) for k, v in bands.items()]

    def resid(p, blend):
        r = []
        for ds in sets:
            A = ds.A(p)
            if blend:
                c = ds.lin(A)
                m = c[0] * A + c[1]
            else:
                w = 1 / (ds.fe0 * ds.scale) ** 2
                m = (w * A * ds.f).sum() / (w * A * A).sum() * A
            r.append(((ds.f - m) / (ds.fe0 * ds.scale))[ds.keep])
        return np.concatenate(r)

    def fit(sign, blend, tE0):
        best = None
        for u0 in (0.03, 0.1, 0.3, 0.6):
            for pn, pe in ((0, 0.15), (0.1, 0.2), (-0.1, 0.2), (0.2, 0.2), (0, 0.3), (0.27, 0.0), (0.1, 0.27)):
                x0 = [row.paczynski2_tmax, sign * u0, tE0, pn, pe]
                lo = [x0[0] - 50, 0 if sign > 0 else -2, 5, -2, -2]
                hi = [x0[0] + 50, 2 if sign > 0 else 0, 2000, 2, 2]
                r = least_squares(lambda p: resid(p, blend), np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6),
                                  bounds=(lo, hi))
                if best is None or r.cost < best.cost:
                    best = r
        return best

    res = dict(source_id=sid, catalogue=dict(tE=float(row.paczynski2_te), u0=float(row.paczynski2_u0),
                                             piEN=float(row.paczynski2_parallax_north),
                                             piEE=float(row.paczynski2_parallax_east),
                                             fs_G_paczynski1=float(row.paczynski1_fs_g)))
    for sign, tag in ((1, "p"), (-1, "m")):
        for ds in sets:
            ds.scale, ds.keep = 1.0, np.ones(len(ds.t), bool)
        b = fit(sign, True, max(row.paczynski2_te, 5))
        J.rescale_and_clip(sets, b.x)
        b = fit(sign, True, b.x[2])
        nb = fit(sign, False, max(row.paczynski2_te, 5))
        fs = {ds.name: float((lambda c: c[0] / (c[0] + c[1]))(ds.lin(ds.A(b.x)))) for ds in sets}
        res[tag] = dict(chi2_blend=2 * b.cost, chi2_noblend=2 * nb.cost, dchi2=2 * (nb.cost - b.cost),
                        n=int(sum(ds.keep.sum() for ds in sets)), scales={ds.name: ds.scale for ds in sets},
                        blend=dict(zip(["t0", "u0", "tE", "piEN", "piEE"], map(float, b.x)),
                                   piE=float(np.hypot(*b.x[3:])), fs=fs),
                        noblend=dict(zip(["t0", "u0", "tE", "piEN", "piEE"], map(float, nb.x)),
                                     piE=float(np.hypot(*nb.x[3:]))))
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
