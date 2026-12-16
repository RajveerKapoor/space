import sys, json, glob, numpy as np
sys.path.insert(0,'/home/user/space/rk-5/code/snii')
from compare_v20 import synmag, vega, my_models, merge, ccm89, THETA_V, KM_PER_MPC, EBV_V20, CZ
from scipy.optimize import brentq
vg=vega()
lam=np.linspace(2000,12000,5000)
def bb(T):
    h,c,k=6.626e-27,2.998e10,1.381e-16
    l=lam*1e-8
    return np.pi*2*h*c**2/l**5/(np.exp(h*c/(l*k*T))-1)*1e-8   # pi B_lambda, erg/s/cm2/A
cache={}
def bbm(T):
    if T not in cache: cache[T]={b:synmag(lam,bb(T),b,vg)[0] for b in 'BVI'}
    return cache[T]
Ts=np.arange(4000,15001,50.)
BV=np.array([bbm(T)['B']-bbm(T)['V'] for T in Ts]); VI=np.array([bbm(T)['V']-bbm(T)['I'] for T in Ts])
def zeta(m, pair):
    a,b=pair
    c=m[a]-m[b]; arr=BV if pair==('B','V') else VI
    T=np.interp(-c,-arr,Ts)
    mb=bbm(round(T/50)*50)
    z2=10**(-0.4*(m['V']-mb['V'])) if 'V' in pair else 10**(-0.4*(m['I']-mb['I']))
    return T, np.sqrt(z2)
print('my models:')
for m in my_models(['/home/user/space/rk-5/results/snii/models','/home/user/space/rk-5/results/snii/models_em']):
    mg={b:synmag(m['lam'],m['S'],b,vg)[0] for b in 'BVI'}
    T,z=zeta(mg,('B','V')); T2,z2=zeta(mg,('V','I'))
    print(f"  {m['file']:20s} T_ph={m['T']:.0f} B-V={mg['B']-mg['V']:.3f} T_BV={T:.0f} zeta_BV={z:.3f} | T_VI={T2:.0f} zeta_VI={z2:.3f}")
print('V20 emulator (99em, Theta from their Theta/v table):')
for ep in (9,14,19):
    d=np.load(f'/tmp/claude-0/s/917648213917/scratchpad/v20ext/max_like_99em_{ep}.npz')
    leg=eval(str(d['legend']),{},{}); T,v,n=leg['TARDIS']
    l,f=merge(d,'mod'); z=CZ['99em']/2.998e5
    f0=f*10**(0.4*3.1*0.10*ccm89(l,3.1)); l0=l/(1+z)
    th=THETA_V[('99em',ep)]*v*86400/KM_PER_MPC
    S=f0/th**2
    mg={b:synmag(l0,S,b,vg)[0] for b in 'BVI'}
    Tc,zz=zeta(mg,('B','V'))
    print(f"  99em_{ep} T_ph={T:.0f} B-V={mg['B']-mg['V']:.3f} T_BV={Tc:.0f} zeta_BV={zz:.3f}")
