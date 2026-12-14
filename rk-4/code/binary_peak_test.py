"""Close-binary lens test for GaiaDR3-ULENS-023: can the 'dark' lens be an unresolved pair of stars?

A binary lens whose components are separated by s (in units of the total-mass theta_E) produces a central caustic
of size ~s^2 for s << 1 and perturbs a high-magnification peak (u0 = 0.03). For each (s, q, alpha) on a grid the
light curve is refitted with a point-source binary lens (t0, u0, tE, pi_EN, pi_EE free; each data set with its own
source and blend flux; error scales and clipping fixed at the single-lens fit), and compared with the single lens.

Data: Gaia DR4 G, BP and RP epoch photometry, and the public ASAS-SN V light curve (AP53935397; Shappee et al. 2014,
Jayasinghe et al. 2019), which samples the peak at -4.5, -3.5, +4.5 and +6.5 d.

Binary-lens magnification: the 5th-order complex polynomial of Witt & Mao (1995), solved for all epochs at once from
batched companion matrices; images are kept if they satisfy the lens equation.

usage: python binary_peak_test.py out.json [q ...]
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U

SID = 6059816980526317568
ASASSN = "../data/asassn/ulens023_AP53935397.csv"


def pmul(a, b):
    """Batched polynomial product; a, b: (n, da), (n, db), highest power first."""
    n, da = a.shape
    db = b.shape[1]
    out = np.zeros((n, da + db - 1), complex)
    for i in range(da):
        out[:, i:i + db] += a[:, i:i + 1] * b
    return out


def padd(*ps):
    d = max(p.shape[1] for p in ps)
    out = np.zeros((ps[0].shape[0], d), complex)
    for p in ps:
        out[:, d - p.shape[1]:] += p
    return out


def binary_magnification(zeta, s, q):
    """Point-source magnification of a binary lens (total mass 1, separation s, mass ratio q = m2/m1), with the
    centre of mass at the origin and the lenses on the real axis; zeta: complex source positions."""
    zeta = np.atleast_1d(zeta).astype(complex)
    n = len(zeta)
    m1, m2 = 1 / (1 + q), q / (1 + q)
    z1, z2 = -s * m2, s * m1
    zb = np.conj(zeta)[:, None]
    one = np.ones((n, 1), complex)
    D = np.hstack([one, -(z1 + z2) * one, z1 * z2 * one])
    N = np.hstack([zb, -zb * (z1 + z2) + m1 + m2, zb * z1 * z2 - m1 * z2 - m2 * z1])
    P1, P2 = N - z1 * D, N - z2 * D
    lin = np.hstack([-one, zeta[:, None]])  # (zeta - z)
    poly = padd(pmul(lin, pmul(P1, P2)), m1 * pmul(D, P2), m2 * pmul(D, P1))
    lead = poly[:, :1]
    c = poly[:, 1:] / lead
    deg = c.shape[1]
    comp = np.zeros((n, deg, deg), complex)
    comp[:, 0, :] = -c
    comp[:, np.arange(1, deg), np.arange(deg - 1)] = 1
    roots = np.linalg.eigvals(comp)  # (n, 5)
    zr = roots
    defl = m1 / (np.conj(zr) - z1) + m2 / (np.conj(zr) - z2)
    err = np.abs(zeta[:, None] - (zr - defl))
    dd = m1 / (np.conj(zr) - z1) ** 2 + m2 / (np.conj(zr) - z2) ** 2
    det = 1 - np.abs(dd) ** 2
    good = err < 1e-6 * np.maximum(1, np.abs(zeta)[:, None])
    return np.where(good, 1 / np.abs(det), 0.0).sum(axis=1)


class BDS(J.DS):
    """A data set whose model is a binary lens with fixed (s, q, alpha)."""
    s = q = alpha = None

    def A(self, p):
        tau, beta, _, _ = U.trajectory(self.geo, p)
        if BDS.s is None or BDS.s <= 0:
            return U.magnification(np.hypot(tau, beta))
        zeta = (tau + 1j * beta) * np.exp(-1j * BDS.alpha)
        return binary_magnification(zeta, BDS.s, BDS.q)


def load_sets(ra, dec, t0par):
    path = C.epoch_files()[SID]
    ph = U.load_photometry(path)
    sets = [BDS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    for band in ("bp", "rp"):
        x = U.load_photometry_band(path, band)
        sets.append(BDS(f"Gaia_{band.upper()}", x["t"], x["f"], x["fe"], U.Geometry(x["t"], ra, dec, t0par)))
    d = pd.read_csv(ASASSN)
    d = d[(d.flux_err > 0) & (d.mag_err < 0.25) & np.isfinite(d.flux)]
    t = d.hjd.values - U.JD0
    sets.append(BDS("ASASSN_V", t, d.flux.values, d.flux_err.values, U.Geometry(t, ra, dec, t0par, scale=1.0)))
    return sets


def main(out, qs):
    path = C.epoch_files()[SID]
    a = U.load_astrometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s0 = json.load(open(f"../results/xp_cal/{SID}.json"))
    res = dict(source_id=SID, data={}, single={}, grid=[])
    for br, sign in (("p", 1), ("m", -1)):
        t0par = s0[br]["phot"]["t0par"]
        sets = load_sets(ra, dec, t0par)
        M = CA.Model(sets, sign)
        BDS.s = None
        p0 = np.array(s0[br]["phot"]["pmap"])
        r = least_squares(M.resid, p0, method="lm", x_scale="jac")
        J.rescale_and_clip(sets, r.x)
        for ds in sets:  # never clip near the peak: that is where a binary would show
            ds.keep |= np.abs(ds.t - r.x[0]) < 25
        r = least_squares(M.resid, r.x, method="lm", x_scale="jac")
        chi_single = M.chi2(r.x)
        res["data"][br] = {ds.name: dict(n=int(ds.keep.sum()), scale=round(float(ds.scale), 3),
                                         n_within_10d=int((np.abs(ds.t - r.x[0]) < 10).sum())) for ds in sets}
        fsA = {ds.name: round(float(ds.lin(ds.A(r.x))[0] / ds.lin(ds.A(r.x)).sum()), 3) for ds in sets}
        res["single"][br] = dict(p=r.x.tolist(), chi2=chi_single, fs=fsA,
                                 piE=float(np.hypot(r.x[3], r.x[4])))
        print(br, "single", chi_single, r.x, fsA, flush=True)
        for q in qs:
            for s in (0.02, 0.03, 0.05, 0.07, 0.1, 0.14, 0.2, 0.3, 0.5, 0.7, 1.0):
                best = None
                for al in np.radians(np.arange(0, 180, 15)):
                    BDS.s, BDS.q, BDS.alpha = s, q, al
                    try:
                        rb = least_squares(M.resid, r.x, method="trf", x_scale="jac", max_nfev=300)
                    except Exception:
                        continue
                    c2 = M.chi2(rb.x)
                    if not np.isfinite(c2):
                        continue
                    row = dict(branch=br, q=q, s=s, alpha_deg=float(np.degrees(al)), chi2=c2,
                               dchi2=c2 - chi_single, p=rb.x.tolist())
                    res["grid"].append(row)
                    if best is None or c2 < best["chi2"]:
                        best = row
                BDS.s = None
                print(br, f"q={q} s={s}: min dchi2 = {best['dchi2']:.1f} at alpha {best['alpha_deg']:.0f}", flush=True)
        BDS.s = None
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    qs = [float(x) for x in sys.argv[2:]] or [1.0]
    main(sys.argv[1], qs)
