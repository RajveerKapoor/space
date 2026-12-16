"""Diagnostic only: per-iteration t_rad / W profiles (current vs estimated) for one S1 model at low packet count."""
import sys, time
import numpy as np, yaml, astropy.units as u
sys.path.insert(0, "/home/user/space/rk-5/code/snii")
from iip_model import make_config, photosphere

t_exp, v_star, n, Z, T_inner = map(float, sys.argv[1:6]); out = sys.argv[6]
packets = float(sys.argv[7]); iters = int(sys.argv[8]); nth = int(sys.argv[9])
from tardis.io.configuration.config_reader import Configuration
from tardis.workflows.type_iip_workflow import TypeIIPWorkflow
cfgd, meta = make_config(t_exp, v_star, n, Z, T_inner, packets, iters, packets, 30)
yaml.safe_dump(cfgd, open(out + ".yml", "w"), sort_keys=False)
conf = Configuration.from_yaml(out + ".yml"); conf.montecarlo.nthreads = nth
wf = TypeIIPWorkflow(conf); wf.show_progress_bars = False
orig = wf.check_convergence; t0 = time.time(); rec = []
def hooked(est):
    st = wf.simulation_state
    tr = np.asarray(st.t_radiative.value, float); w = np.asarray(st.dilution_factor, float)
    te = np.asarray(est["t_radiative"].value, float); we = np.asarray(est["dilution_factor"], float)
    ps = wf.plasma_solver; geo = st.geometry
    vin = geo.v_inner_active.to(u.km/u.s).value; vout = geo.v_outer_active.to(u.km/u.s).value
    v_ph, T_ph, _ = photosphere(vin, vout, np.asarray(ps.electron_densities, float), np.asarray(ps.t_electrons, float), t_exp*86400)
    J = w*tr**4; Je = we*te**4
    k = len(tr); sel = [0, k//4, k//2, 3*k//4, k-1]
    print(f"IT {wf.completed_iterations+1:2d} t={time.time()-t0:.0f}s T_ph={T_ph:.0f} v_ph={v_ph:.0f} "
          f"med(te/tr)={np.median(te/tr):.4f} med(we/w)={np.median(we/w):.4f} med(Je/J)={np.median(Je/J):.4f} | "
          + " ".join(f"[{i}] tr={tr[i]:.0f} te={te[i]:.0f} w={w[i]:.3g} we={we[i]:.3g}" for i in sel), flush=True)
    rec.append(dict(tr=tr, w=w, te=te, we=we, T_ph=T_ph, v_ph=v_ph))
    return orig(est)
wf.check_convergence = hooked
wf.run()
np.save(out + ".npy", rec, allow_pickle=True)
print("END", time.time()-t0, flush=True)
