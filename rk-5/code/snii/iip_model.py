"""Run one Vogl-style SN II model with the TARDIS-main Type IIP workflow.

Set-up follows Vogl+19 (1811.02543) / Vogl+20 (1911.04444), as encoded in the
TARDIS regression model ctardis_complex.yml (verified: CNO-equilibrium H/He/C/N/O,
metals = 1.31 x Asplund09 solar, rho_0 from Vogl+19 eq. 35, inner boundary tau_e ~ 20).

usage: python iip_model.py t_exp_d v_star_kms n Z T_inner_K out.npz [packets iters last_packets nshells]
"""
import sys, time, copy
import numpy as np
import yaml
from astropy import units as u

TEMPLATE = "/tmp/claude-0/s/917648213917/scratchpad/trd/tardis/tardis/workflows/tests/data/ctardis_complex.yml"
ATOM = "/tmp/claude-0/s/917648213917/scratchpad/trd/repo/atom_data/christians_atomdata_converted_04Dec25.h5"
Z_TEMPLATE = 1.31          # metallicity of the template model in units of A09 solar (Fe, Mg, Si all give 1.31)
CNO = ("H", "He", "C", "N", "O")
M_H, SIGMA_T, MU_E = 1.6735575e-24, 6.6524587e-25, 1.52
TAU_IN, TAU_OUT = 20.0, 1.0e-3


def make_config(t_exp_d, v_star, n, Z, T_inner, packets=5e5, iters=12, last=2e6, nshells=30):
    cfg = yaml.safe_load(open(TEMPLATE))
    t_s = t_exp_d * 86400.0
    rho_star = 2.0 * (n - 1.0) * M_H * MU_E / (3.0 * v_star * 1e5 * t_s * SIGMA_T)   # Vogl+19 eq. 35
    v_in = v_star * (TAU_IN / (2.0 / 3.0)) ** (-1.0 / (n - 1.0))
    v_out = v_star * (TAU_OUT / (2.0 / 3.0)) ** (-1.0 / (n - 1.0))
    st = cfg["model"]["structure"]
    st["density"].update({"exponent": -float(n), "rho_0": f"{rho_star:.6e} g/cm^3",
                          "time_0": f"{t_exp_d} day", "v_0": f"{v_star} km/s"})
    st["velocity"].update({"start": f"{v_in:.3f} km/s", "stop": f"{v_out:.3f} km/s", "num": int(nshells)})
    ab = cfg["model"]["abundances"]
    metals = {k: float(v) * Z / Z_TEMPLATE for k, v in ab.items() if k not in CNO and k != "type"}
    cno = {k: float(ab[k]) for k in CNO}
    s_cno = sum(cno.values()); s_met = sum(metals.values())
    for k in cno:
        ab[k] = cno[k] / s_cno * (1.0 - s_met)
    ab.update(metals)
    cfg["supernova"]["time_explosion"] = f"{t_exp_d} day"
    cfg["plasma"]["initial_t_inner"] = f"{T_inner} K"
    mc = cfg["montecarlo"]
    mc.update({"no_of_packets": float(packets), "last_no_of_packets": float(last), "iterations": int(iters)})
    mc["convergence_strategy"]["stop_if_converged"] = False
    cfg["atom_data"] = ATOM
    return cfg, dict(rho_star=rho_star, v_in=v_in, v_out=v_out)


def photosphere(v_inner, v_outer, n_e, T_e, t_s):
    """tau_e = 2/3 location (linear interpolation of cumulative tau in each shell) and T_e there."""
    dr = (v_outer - v_inner) * 1e5 * t_s
    dtau = SIGMA_T * n_e * dr
    tau_out_edge = np.concatenate([np.cumsum(dtau[::-1])[::-1][1:], [0.0]])   # tau at outer edge of each shell
    tau_in_edge = tau_out_edge + dtau
    k = np.where((tau_in_edge >= 2/3) & (tau_out_edge < 2/3))[0]
    if len(k) == 0:
        return np.nan, np.nan, tau_in_edge[0]
    k = k[0]
    frac = (tau_in_edge[k] - 2/3) / dtau[k]                 # fraction of shell k from its inner edge
    v_ph = v_inner[k] + frac * (v_outer[k] - v_inner[k])
    vc = 0.5 * (v_inner + v_outer)
    T_ph = np.interp(v_ph, vc, T_e)
    return v_ph, T_ph, tau_in_edge[0]


def main():
    a = sys.argv[1:]
    t_exp, v_star, n, Z, T_inner = map(float, a[:5]); out = a[5]
    packets = float(a[6]) if len(a) > 6 else 5e5
    iters = int(a[7]) if len(a) > 7 else 12
    last = float(a[8]) if len(a) > 8 else 2e6
    nsh = int(a[9]) if len(a) > 9 else 30
    from tardis.io.configuration.config_reader import Configuration
    from tardis.workflows.type_iip_workflow import TypeIIPWorkflow
    cfgd, meta = make_config(t_exp, v_star, n, Z, T_inner, packets, iters, last, nsh)
    cfgfile = out.replace(".npz", ".yml")
    yaml.safe_dump(cfgd, open(cfgfile, "w"), sort_keys=False)
    t0 = time.time()
    conf = Configuration.from_yaml(cfgfile)
    conf.montecarlo.nthreads = 4
    wf = TypeIIPWorkflow(conf); wf.show_progress_bars = False
    wf.run()
    wall = time.time() - t0
    ps = wf.plasma_solver
    geo = wf.simulation_state.geometry
    vin = geo.v_inner_active.to(u.km / u.s).value; vout = geo.v_outer_active.to(u.km / u.s).value
    ne = np.asarray(ps.electron_densities, float); Te = np.asarray(ps.t_electrons, float)
    t_s = t_exp * 86400.0
    v_ph, T_ph, tau_in = photosphere(vin, vout, ne, Te, t_s)
    sp = wf.spectrum_solver.spectrum_real_packets
    lam = sp.wavelength.to(u.AA).value; Llam = sp.luminosity_density_lambda.to(u.erg / u.s / u.AA).value
    np.savez(out, lam=lam, Llam=Llam, v_inner=vin, v_outer=vout, n_e=ne, T_e=Te,
             t_rad=np.asarray(wf.simulation_state.t_radiative.value, float),
             w=np.asarray(wf.simulation_state.dilution_factor, float),
             v_ph=v_ph, T_ph=T_ph, tau_inner=tau_in, t_exp=t_exp, v_star=v_star, n=n, Z=Z,
             T_inner=T_inner, wall=wall, converged=bool(wf.converged), iters=wf.completed_iterations,
             packets=packets, last=last, **meta)
    print(f"DONE t={t_exp} v*={v_star} n={n} Z={Z} Tin={T_inner} -> v_ph={v_ph:.0f} T_ph={T_ph:.0f} "
          f"tau_in={tau_in:.1f} L={np.trapezoid(Llam, lam):.3e} wall={wall:.0f}s conv={wf.converged}", flush=True)


if __name__ == "__main__":
    main()
