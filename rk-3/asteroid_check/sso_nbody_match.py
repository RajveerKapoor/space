import numpy as np, pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
import astropy.units as u
_src=open('sso_twobody_search.py').read().split("jd=2457000")[0]; exec('\n'.join(l for l in _src.splitlines() if not l.startswith('print(') and not l.startswith('r_e')))   # reuse loaders/kep2xyz/radec
jd=2457000+1850.474
ra,de,D,R=radec(jd); tra,tde=106.8934,48.6895
sep=np.degrees(np.arccos(np.clip(np.sin(np.radians(de))*np.sin(np.radians(tde))+np.cos(np.radians(de))*np.cos(np.radians(tde))*np.cos(np.radians(ra-tra)),-1,1)))
sel=np.where(sep<4)[0]; print(len(sel),'candidates within 4 deg (two-body)')
k2=0.01720209895**2
pl={'jupiter':9.5479194e-4,'saturn':2.8588567e-4,'earth':3.0404326e-6,'venus':2.4478383e-6,'mars':3.2271514e-7,'uranus':4.366244e-5,'neptune':5.151389e-5}
grid=np.arange(2456900.5,2458900.5,2.0); tg=Time(grid,format='jd',scale='tdb')
with solar_system_ephemeris.set('builtin'):
    sun=get_body_barycentric('sun',tg).xyz.to(u.au).value
    P={n:CubicSpline(grid,(get_body_barycentric(n,tg).xyz.to(u.au).value-sun).T) for n in pl}
def rhs(t,s):
    r=s[:3]; acc=-k2*r/np.linalg.norm(r)**3
    for n,m in pl.items():
        rp=P[n](t); dr=rp-r; acc+=k2*m*(dr/np.linalg.norm(dr)**3-rp/np.linalg.norm(rp)**3)
    return np.concatenate([s[3:],acc])
obs=np.load('track_s20.npy')   # t, x, y, ra, dec, z, flux
times=2457000+obs[:,0]
with solar_system_ephemeris.set('builtin'):
    tt=Time(times,format='jd',scale='tdb'); E=(get_body_barycentric('earth',tt).xyz-get_body_barycentric('sun',tt).xyz).to(u.au).value
res=[]
for j in sel:
    s0=sv[j]; t0=ep[j]
    sol=solve_ivp(rhs,(t0,times.max()+0.01),s0,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    # light-time iteration
    out=[]
    for i,tj in enumerate(times):
        tau=0
        for _ in range(3):
            r=sol.sol(tj-tau)[:3]; g=r-E[:,i]; Dd=np.linalg.norm(g); tau=Dd*0.0057755183
        out.append((np.degrees(np.arctan2(g[1],g[0]))%360,np.degrees(np.arcsin(g[2]/Dd)),Dd,np.linalg.norm(r)))
    out=np.array(out)
    dra=((out[:,0]-obs[:,3]+180)%360-180)*np.cos(np.radians(obs[:,4]))*3600; dde=(out[:,1]-obs[:,4])*3600
    vra=np.polyfit(times*24,out[:,0],1)[0]*np.cos(np.radians(out[0,1]))*3600; vde=np.polyfit(times*24,out[:,1],1)[0]*3600
    res.append((np.hypot(dra,dde).mean(),d.number_mp.values[j],d.denomination.values[j],np.mean(dra),np.mean(dde),vra,vde,out[0,2],out[0,3]))
res.sort()
print('observed rate RA -26.1 Dec -8.9 "/h')
for r in res[:12]: print(f'{r[1]:7d} {r[2]:14s} offset {r[0]/60:7.2f} arcmin (dRA {r[3]/60:+7.2f}, dDec {r[4]/60:+7.2f})  rate {r[5]:+6.1f} {r[6]:+6.1f} "/h  Delta {r[7]:.2f} r {r[8]:.2f}')
