"""Convergence diagnostic / pre-registered retry for the S1 TARDIS models.

Same set-up as iip_model.py, but records, at every iteration, the TARDIS convergence criterion
(fraction of shells whose t_rad and W estimates change by < threshold) and the photospheric
T_ph, v_ph of the current plasma state. Writes <out>.npz (final state, same keys as iip_model)
and <out>.conv.txt (per-iteration table).

Usage: conv_diag.py t_exp v_star n Z T_inner out.npz [packets] [iters] [last] [stop_if_converged 0/1] [nthreads]
"""
import sys, time
import numpy as np
import yaml
import astropy.units as u

sys.path.insert(0, "/home/user/space/rk-5/code/snii")
from iip_model import make_config, photosphere  # noqa: E402


def main():
    a = sys.argv[1:]
    t_exp, v_star, n, Z, T_inner = map(float, a[:5]); out = a[5]
    packets = float(a[6]) if len(a) > 6 else 1e6
    iters = int(a[7]) if len(a) > 7 else 12
    last = float(a[8]) if len(a) > 8 else 4e6
    stop = bool(int(a[9])) if len(a) > 9 else False
    nth = int(a[10]) if len(a) > 10 else 4
    from tardis.io.configuration.config_reader import Configuration
    from tardis.workflows.type_iip_workflow import TypeIIPWorkflow
    cfgd, meta = make_config(t_exp, v_star, n, Z, T_inner, packets, iters, last, 30)
    cfgd["montecarlo"]["convergence_strategy"]["stop_if_converged"] = stop
    cfgfile = out.replace(".npz", ".yml")
    yaml.safe_dump(cfgd, open(cfgfile, "w"), sort_keys=False)
    t0 = time.time()
    conf = Configuration.from_yaml(cfgfile)
    conf.montecarlo.nthreads = nth
    wf = TypeIIPWorkflow(conf); wf.show_progress_bars = False
    t_s = t_exp * 86400.0
    rows = []
    orig = wf.check_convergence

    def hooked(estimated_values):
        st = wf.simulation_state
        res = {}
        for key, solver in wf.convergence_solvers.items():
            cur = np.asarray(getattr(st, key).value if hasattr(getattr(st, key), "value") else getattr(st, key), float)
            est = estimated_values[key]
            est = np.asarray(est.value if hasattr(est, "value") else est, float)
            rel = np.abs(cur - est) / est
            res[key] = (np.mean(rel < solver.threshold), np.median(rel), np.max(rel))
        ps = wf.plasma_solver
        geo = st.geometry
        vin = geo.v_inner_active.to(u.km / u.s).value; vout = geo.v_outer_active.to(u.km / u.s).value
        v_ph, T_ph, _ = photosphere(vin, vout, np.asarray(ps.electron_densities, float),
                                    np.asarray(ps.t_electrons, float), t_s)
        ok = orig(estimated_values)
        rows.append((wf.completed_iterations + 1, res["t_radiative"][0], res["t_radiative"][1], res["t_radiative"][2],
                     res["dilution_factor"][0], res["dilution_factor"][1], res["dilution_factor"][2],
                     T_ph, v_ph, wf.consecutive_converges_count, int(ok), time.time() - t0))
        r = rows[-1]
        print(f"ITER {r[0]:2d} trad_frac={r[1]:.2f} med={r[2]:.4f} max={r[3]:.3f} | W_frac={r[4]:.2f} "
              f"med={r[5]:.4f} max={r[6]:.3f} | T_ph={r[7]:.0f} v_ph={r[8]:.0f} | consec={r[9]} conv={r[10]} "
              f"t={r[11]:.0f}s", flush=True)
        return ok

    wf.check_convergence = hooked
    wf.run()
    wall = time.time() - t0
    ps = wf.plasma_solver
    geo = wf.simulation_state.geometry
    vin = geo.v_inner_active.to(u.km / u.s).value; vout = geo.v_outer_active.to(u.km / u.s).value
    ne = np.asarray(ps.electron_densities, float); Te = np.asarray(ps.t_electrons, float)
    v_ph, T_ph, tau_in = photosphere(vin, vout, ne, Te, t_s)
    sp = wf.spectrum_solver.spectrum_real_packets
    lam = sp.wavelength.to(u.AA).value; Llam = sp.luminosity_density_lambda.to(u.erg / u.s / u.AA).value
    np.savez(out, lam=lam, Llam=Llam, v_inner=vin, v_outer=vout, n_e=ne, T_e=Te,
             t_rad=np.asarray(wf.simulation_state.t_radiative.value, float),
             w=np.asarray(wf.simulation_state.dilution_factor, float),
             v_ph=v_ph, T_ph=T_ph, tau_inner=tau_in, t_exp=t_exp, v_star=v_star, n=n, Z=Z,
             T_inner=T_inner, wall=wall, converged=bool(wf.converged), iters=wf.completed_iterations,
             packets=packets, last=last, conv_table=np.array(rows), **meta)
    with open(out.replace(".npz", ".conv.txt"), "w") as f:
        f.write("# iter trad_frac trad_med trad_max W_frac W_med W_max T_ph v_ph consec conv t_s\n")
        for r in rows:
            f.write(" ".join(f"{x:.5g}" for x in r) + "\n")
    print(f"DONE t={t_exp} v*={v_star} n={n} Z={Z} Tin={T_inner} -> v_ph={v_ph:.0f} T_ph={T_ph:.0f} "
          f"tau_in={tau_in:.1f} L={np.trapezoid(Llam, lam):.3e} wall={wall:.0f}s conv={wf.converged}", flush=True)


if __name__ == "__main__":
    main()
