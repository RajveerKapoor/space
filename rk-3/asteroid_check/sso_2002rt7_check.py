import numpy as np, pandas as pd
src=open('sso_nbody_match.py').read().split("res=[]")[0].replace("sel=np.where(sep<4)[0]; print(len(sel),'candidates within 4 deg (two-body)')","")
exec(src)
row=pd.read_csv('dr4_244436.csv').iloc[0]
s0=np.array([float(x) for x in row.h_state_vector.strip('()').split(',')]); t0=row.epoch_state_vector+2455197.5
sol=solve_ivp(rhs,(t0,times.max()+0.01),s0,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
out=[]
for i,tj in enumerate(times):
    tau=0
    for _ in range(3):
        r=sol.sol(tj-tau)[:3]; g=r-E[:,i]; Dd=np.linalg.norm(g); tau=Dd*0.0057755183
    out.append((np.degrees(np.arctan2(g[1],g[0]))%360,np.degrees(np.arcsin(g[2]/Dd)),Dd,np.linalg.norm(r),np.degrees(np.arccos(np.dot(r,g)/np.linalg.norm(r)/Dd))))
out=np.array(out)
dra=((out[:,0]-obs[:,3]+180)%360-180)*np.cos(np.radians(obs[:,4]))*60; dde=(out[:,1]-obs[:,4])*60
print('DR4 orbit (epoch 2017-04-24) -> geocentric offset from track: dRA %.2f\' dDec %.2f\' (per-point scatter %.2f\')'%(dra.mean(),dde.mean(),np.hypot(dra-dra.mean(),dde-dde.mean()).std()))
print('Delta %.3f AU, r %.3f AU, phase angle %.1f deg'%(out[0,2],out[0,3],out[0,4]))
ph=pd.read_csv('obs_244436.csv'); a=np.degrees(ph.phase_angle.values); gr=ph.g_mag_reduced.values; ok=np.isfinite(gr)
c=np.polyfit(a[ok],gr[ok],1); alpha=out[0,4]
print('Gaia DR4: %d transits, reduced G %.2f-%.2f over phase %.1f-%.1f deg; linear fit slope %.3f mag/deg'%(ok.sum(),gr[ok].min(),gr[ok].max(),a[ok].min(),a[ok].max(),c[0]))
G=np.polyval(c,alpha)+5*np.log10(out[0,2]*out[0,3]); T=G-0.45
print('predicted G at TESS epoch %.2f -> T ~ %.2f -> %.0f e/s (TESS zero point 15000 e/s at T=10)'%(G,T,15000*10**(-0.4*(T-10))))
print('observed: excess in 3x3 box 21-35 e/s, aperture bump ~26-31 e/s')
# parallax needed: displacement of TESS from geocentre perpendicular to line of sight
print('TESS displacement implied by the offset: %.0f km'%(np.radians(np.hypot(dra.mean(),dde.mean())/60)*out[0,2]*1.496e8))
