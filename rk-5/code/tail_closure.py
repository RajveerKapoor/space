"""Tail closure (PATHWAYS_CHALLENGE.md #1; written by the challenger agent, adopted after review).

Theta = [D_M(z*) - D_M(2.33)]/r_d is measured by CMB theta* (with r_*/r_d) and DESI DR2 at z = 2.33. It bounds K1's
high-z escape routes: a non-diluting fraction f_x at z = 2.33, or matter-sector energy exchange rho ~ (1+z)^(3-eps).
r_*/r_d is taken from Planck LCDM (144.39/147.09) and, as a check, from the rk-5 EDE + ladder best fit (CAMB).
"""
import numpy as np
from scipy.integrate import quad
import pandas as pd
D="/home/user/space/rk-4/data/bao/"
m=pd.read_csv(D+"desi_gaussian_bao_ALL_GCcomb_mean.txt",sep=r"\s+",comment="#",names=["z","v","q"])
C=np.loadtxt(D+"desi_gaussian_bao_ALL_GCcomb_cov.txt")
i_dh=11; i_dm=12
DH,DM=m.v[i_dh],m.v[i_dm]; sDH,sDM=np.sqrt(C[i_dh,i_dh]),np.sqrt(C[i_dm,i_dm]); rho=C[i_dh,i_dm]/sDH/sDM
print("DESI z=2.33: DH/rd=%.3f+-%.3f DM/rd=%.3f+-%.3f rho=%.2f"%(DH,sDH,DM,sDM,rho))
zs=1089.9
def tail(f,zeq=3400., wneg=0.0):
    # E(z)/E(2.33): matter+radiation share (1-f), constant component f (w=-1); optional negative-Lambda wneg (fraction, constant)
    R=3.33/(1+zeq)
    def inv(z):
        x=(1+z)/3.33
        e2=(1-f-wneg)*(x**3+R*x**4)/(1+R) + f + wneg
        return 1/np.sqrt(e2)
    return quad(inv,2.33,zs,limit=400,points=[10,100,1000])[0]
for zeq in [3400,3800]:
  for f in [0.0,0.06,0.10,0.20,0.30]:
    T=tail(f,zeq); print("zeq=%d f_x=%.2f : tail/D_H(2.33) = %.3f -> tail/rd = %.2f"%(zeq,f,T,T*DH))
# observed: theta* and rs*/rd
import sys
th=1.04110e-2; rr=float(sys.argv[1]) if len(sys.argv)>1 else 144.39/147.09
DMs=1/th*rr
print("CMB: DM(z*)/rd = %.2f (rs*/rd=%.4f, Planck LCDM); tail_obs/rd = %.2f"%(DMs,rr,DMs-DM))
# uncertainty: DESI DM(2.33) + DH scaling + 0.3%% on rs*/rd
print("sigma tail_obs from DM(2.33): %.2f ; from 0.3%% rs*/rd: %.2f"%(sDM, 0.003*DMs))
# combined sigma with DM-DH covariance and 0.3% (and 0.5%) rs*/rd systematic
from scipy.optimize import brentq
def sig(f, rsys):
    k=tail(f)
    var=sDM**2 + (k*sDH)**2 + 2*k*rho*sDM*sDH + (rsys*DMs)**2
    return ((tail(f)*DH) - (DMs-DM))/np.sqrt(var)
for rsys in [0.003,0.005]:
    print("rs*/rd sys %.1f%%:"%(100*rsys), " ".join("f=%.2f:%.1fs"%(f,sig(f,rsys)) for f in [0.06,0.10,0.15,0.20,0.30]))
    for n in [2,3]:
        print("   f_x upper bound at %d sigma: %.3f"%(n, brentq(lambda f: sig(f,rsys)-n, 0.0, 0.5)))
# energy-exchange family: matter dilutes as (1+z)^(3-eps) above z=2.33 (no constant component)
def tail_eps(eps):
    R=3.33/3401
    return quad(lambda z: 1/np.sqrt((( (1+z)/3.33)**(3-eps) + R*((1+z)/3.33)**4)/(1+R)),2.33,zs,limit=400,points=[10,100,1000])[0]
for eps in [0.0,0.05,0.1,0.2]:
    print("energy-exchange eps=%.2f: tail/rd=%.2f"%(eps, tail_eps(eps)*DH))
