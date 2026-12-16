"""Challenger 3: Asimov power if W_L-P2 is true, with and without attack A's same-scale test (neutral U2, b~N(1,0.05)).
Run: python3 -I -B p2ss.py > p2ss.out
"""
import importlib.util, math
spec = importlib.util.spec_from_file_location("v2", "/home/user/space/rk-5/results/challenger3/variants2.py")
v2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v2)
jt, sn = v2.jt, v2.sn
h, f, b = 68.5, 0.019, 1.0
for early in ("BAO+BBN", "CMB-SPA"):
    for use_ss in (False, True):
        d = dict(jt.D, SS=v2.SS)
        d.update(O1=(73.18, d["O1"][1]), SBF=(h*(1+f), d["SBF"][1]), TF=(h*(1+f), d["TF"][1]), SCM=(h*(1+f), d["SCM"][1]),
                 N42=(0.0, d["N42"][1]), TSCT=(1.0, d["TSCT"][1]), EPMR=(b, d["EPMR"][1]), EPMH=(h*(1+f)/b, d["EPMH"][1]),
                 SS=(-5*math.log10(73.18/h), v2.SS[1]))
        rk, ck, asym, A, sA = jt.SEL["neutral"]
        u2A = jt.u2_curve(rk, ck, asym, A, sA, shift_to=h)
        res = v2.run2("neutral", early, 0.05, (0.019, 0.014), d, use_ss, 6.8, u2override=u2A)
        own = res["L-P2"][0]
        bestE = min(v[0] for m, v in res.items() if v2.WORLD2[m] == "W_E") - own
        print(f"{early} SS {use_ss}: P2 true -> reject best W_E {math.sqrt(max(bestE,0)):.2f} (P>=4sig {sn.pdec(bestE):.2f}); own chi2 {own:.2f}")
