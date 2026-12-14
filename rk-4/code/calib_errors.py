"""Calibrate the astrometric error model with the 90-degree rotation.

For each event (catalogue trajectory and branch) the AL data are fitted with the template rotated by 90 deg. The
part of that z which is not explained by leakage of the phi = 0 signal,
    w = (z(90) - z(0) C(90)) / sqrt(1 - C(90)^2),
is pure noise if the errors are right, whatever the real deflection is: w ~ N(0, 1). Its scatter over the events
measures the error scale. (z(270) = -z(90), so one angle is used.)

usage: python calib_errors.py population.csv out.csv
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import common as C
import event_audit as E
import ulens as U


def one(args):
    sid, path, row = args
    try:
        a = U.load_astrometry(path)
        ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
        t0par = row["t0par"] if np.isfinite(row["t0par"]) else row["paczynski2_tmax"]
        geo = U.Geometry(a["t"], ra, dec, t0par)
        p = (row["paczynski2_tmax"], row["paczynski2_u0"], row["paczynski2_te"], row["paczynski2_parallax_north"],
             row["paczynski2_parallax_east"])
        y = a["w"]
        out = dict(source_id=sid, g=a["g_mag"], excess=a["excess"])
        for name, e0 in (("", np.sqrt(a["e"] ** 2 + a["excess"] ** 2)), ("_noexc", a["e"].copy())):
            tm, _ = E.lens_template(a, geo, p, 1.0)
            _, _, chi = E.wls(E.design(a, [tm]), y, e0)
            s = np.sqrt(max(1.0, chi / (len(y) - 6)))
            e = e0 * s
            W = 1 / e ** 2
            X0 = E.design(a)
            Q, _ = np.linalg.qr(X0 * np.sqrt(W)[:, None])

            def proj(v):
                vw = v * np.sqrt(W)
                return vw - Q @ (Q.T @ vw)

            yp = proj(y)
            T = {ph: proj(E.lens_template(a, geo, p, 1.0, np.radians(ph))[0]) for ph in (0, 90)}
            z = {ph: (T[ph] @ yp) / np.sqrt(T[ph] @ T[ph]) for ph in T}
            c90 = (T[0] @ T[90]) / np.sqrt((T[0] @ T[0]) * (T[90] @ T[90]))
            out.update({f"z0{name}": z[0], f"z90{name}": z[90], f"c90{name}": c90, f"s{name}": s,
                        f"w{name}": (z[90] - z[0] * c90) / np.sqrt(max(1 - c90 ** 2, 1e-6))})
        return out
    except Exception as ex:  # noqa: BLE001
        return dict(source_id=sid, error=str(ex)[:100])


def main(pop, out):
    d = pd.read_csv(pop)
    d = d[d.thetaE.notna() & ~d.piE_zero.fillna(False).astype(bool)]
    ml = C.ml_table()
    files = C.epoch_files()
    jobs = [(sid, files[sid], ml.loc[sid].to_dict()) for sid in d.source_id if sid in files]
    with ProcessPoolExecutor(2) as ex:
        res = list(ex.map(one, jobs, chunksize=8))
    r = pd.DataFrame(res)
    r.to_csv(out, index=False)
    for name in ("", "_noexc"):
        w = r["w" + name].dropna()
        m = np.abs(r["c90" + name]) < 0.9
        rs = 1.4826 * np.median(np.abs(w - np.median(w)))
        print(f"{name or 'with excess noise'}: n={len(w)} robust std(w)={rs:.3f} std={w.std():.3f}; |C90|<0.9: "
              f"robust std {1.4826 * np.median(np.abs(w[m] - np.median(w[m]))):.3f} (n={m.sum()}); "
              f"frac |w|>3: {np.mean(np.abs(w) > 3):.3f} (Gauss 0.003); median s {r['s' + name].median():.2f}")
    # vs magnitude
    r["gbin"] = pd.cut(r.g, [0, 15, 16, 17, 18, 19, 21])
    print(r.groupby("gbin", observed=True)["w"].agg(lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))).round(2))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
