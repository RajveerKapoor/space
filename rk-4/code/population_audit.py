"""Population audit of Gaia DR4 astrometric microlensing: signed theta_E for every event with epoch astrometry.

For each event, Gaia's own Level-2 trajectory (both u0 signs) and no blending (Gaia's Level-3 convention) define
the sign-verified template; theta_E is fitted with honest errors (formal (+) AGIS excess noise, rescaled to
chi2/dof = 1 when larger), with a Student-t fit, leave-one-scan-out, and the rotation null test.
Because a physical theta_E is positive, negative values measure how often noise and systematics produce a "signal".

usage: python population_audit.py out.csv [nproc]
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
        if len(a["t"]) < 12:
            return dict(source_id=sid, error="too few transits")
        ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
        t0par = row["t0par"] if np.isfinite(row["t0par"]) else row["paczynski2_tmax"]
        geo = U.Geometry(a["t"], ra, dec, t0par)
        out = dict(source_id=sid, g=a["g_mag"], n_astro=len(a["t"]), excess=a["excess"],
                   gaia_thetaE=row["paczynski3_einstein_radius"], gaia_thetaE_err=row["paczynski3_einstein_radius_error"],
                   tE=row["paczynski2_te"], u0=row["paczynski2_u0"],
                   piE=float(np.hypot(row["paczynski2_parallax_north"], row["paczynski2_parallax_east"])))
        for tag, sgn in (("", 1), ("_flip", -1)):
            p = (row["paczynski2_tmax"], sgn * row["paczynski2_u0"], row["paczynski2_te"],
                 row["paczynski2_parallax_north"], row["paczynski2_parallax_east"])
            if not np.all(np.isfinite(p)) or p[2] <= 0:
                return dict(source_id=sid, error="bad Level-2 parameters")
            if np.hypot(p[3], p[4]) == 0:
                # Gaia fixed pi_E = 0: the trajectory direction is undefined. Use a negligible parallax along north
                # (direction-free analysis only: the rotation scan z(phi) then covers every direction).
                p = (p[0], p[1], p[2], 1e-6, 0.0)
                out["piE_zero"] = True
            res, loo, z = E.astrometric_audit(a, geo, p, 1.0)
            keep = ["chi2_5p", "chi2", "dof", "err_scale", "dchi2", "thetaE", "thetaE_err", "thetaE_t", "thetaE_t_err",
                    "loo_min", "loo_min_err", "loo_max", "loo_nscans", "loo_max_shift_sigma", "z_phys", "z_rot_best",
                    "phi_rot_best", "z_rot_rms", "z_rot_expected_rms", "z_rot_resid_rms", "frac_rot_exceed",
                    "thetaE_blendshift", "thetaE_blendshift_err"]
            out.update({k + tag: res[k] for k in keep})
            out.update({f"zrot{tag}_{10 * i:03d}": float(v) for i, v in enumerate(z)})
            # raw (unrescaled, formal + excess) significance, as Gaia would quote it
            out["z_raw" + tag] = res["thetaE"] / (res["thetaE_err"] / res["err_scale"])
        return out
    except Exception as ex:  # noqa: BLE001
        return dict(source_id=sid, error=str(ex)[:200])


def main(out, nproc=4, skip=None):
    ml = C.ml_table()
    files = C.epoch_files()
    done = set(pd.read_csv(skip).source_id) if skip else set()
    jobs = [(sid, files[sid], ml.loc[sid].to_dict()) for sid in ml.index if sid in files and sid not in done]
    print(f"{len(jobs)} events with epoch data", flush=True)
    with ProcessPoolExecutor(nproc) as ex:
        rows = list(ex.map(one, jobs, chunksize=4))
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    print(f"done: {d.thetaE.notna().sum()} fitted, {d.get('error', pd.Series()).notna().sum()} errors")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4, sys.argv[3] if len(sys.argv) > 3 else None)
