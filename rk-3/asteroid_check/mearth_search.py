import numpy as np
o=np.load('mearth/visits.npy'); t,mag,err,nexp,night,tel,am,fw,span=o.T
BJD0=2457000.0
T0=2584.5203+BJD0; P0=14.114511; sP=0.000163; sT0=0.00706
T14=1.3172/24
nights=np.unique(night)
nidx={n:np.where(night==n)[0] for n in nights}
def depth_for(P,T0,inject=0.0,return_n=False):
    num=0;den=0;nin=0;nn=0
    for n,ii in nidx.items():
        tt=t[ii]
        ph=(tt-T0+0.5*P)%P-0.5*P
        intr=np.abs(ph)<T14/2
        if intr.sum()==0 or (~intr).sum()<3: continue
        y=mag[ii]+inject*intr
        tm=tt-tt.mean()
        A=np.vstack([np.ones_like(tm),tm,intr.astype(float)]).T
        w=1/(err[ii]**2+0.0025**2)  # add 2.5 mmag jitter per visit
        Aw=A*w[:,None]; C=np.linalg.inv(A.T@Aw); c=C@(Aw.T@y)
        r=y-A@c; chi=np.sum(r**2*w)/max(len(y)-3,1)
        var=C[2,2]*max(chi,1)
        num+=c[2]/var; den+=1/var; nin+=intr.sum(); nn+=1
    if den==0: return (np.nan,np.nan,0,0)
    return num/den, 1/np.sqrt(den), nin, nn
d,e,nin,nn=depth_for(P0,T0)
print(f'Nominal TESS ephemeris: depth {d*1e3:.3f} +- {e*1e3:.3f} mmag ({d/e:.2f} sigma), in-transit visits {nin}, nights {nn}')
# expected: 930 ppm -> 1.01 mmag
# scan period within +-5 sigma
Ps=np.linspace(P0-5*sP,P0+5*sP,201)
res=np.array([depth_for(P,T0) for P in Ps])
snr=res[:,0]/res[:,1]
k=np.nanargmax(snr)
print(f'Period scan +-5 sigma: max SNR {snr[k]:.2f} at P={Ps[k]:.6f} ({(Ps[k]-P0)/sP:+.2f} sigma), depth {res[k,0]*1e3:.3f}+-{res[k,1]*1e3:.3f} mmag, nin {res[k,2]:.0f}')
# prior-weighted (gaussian in P)
wP=np.exp(-0.5*((Ps-P0)/sP)**2)
ok=np.isfinite(res[:,0])
np.save('mearth/scan.npy',np.c_[Ps,res])
# null distribution: random T0 shifts (avoid true phase +-3 durations)
rng=np.random.default_rng(1)
null=[]
for i in range(1500):
    sh=rng.uniform(0.02,0.98)*P0
    if min(sh,P0-sh)<4*T14: continue
    dd,ee,_,_=depth_for(P0,T0+sh)
    null.append((dd,ee))
null=np.array(null); z=null[:,0]/null[:,1]
print(f'Null (random phases, n={len(null)}): depth mean {np.nanmean(null[:,0])*1e3:.3f} mmag, empirical std {np.nanstd(null[:,0])*1e3:.3f} mmag, median formal err {np.nanmedian(null[:,1])*1e3:.3f}; z std {np.nanstd(z):.2f}')
print('fraction of null with depth >= nominal:', np.mean(null[:,0]>=d))
# max over period scan in null: rerun scan for some random phases
mx=[]
for i in range(150):
    sh=rng.uniform(0.05,0.95)*P0
    if min(sh,P0-sh)<4*T14: continue
    r=np.array([depth_for(P,T0+sh) for P in Ps[::5]])
    mx.append(np.nanmax(r[:,0]/r[:,1]))
mx=np.array(mx); print(f'Null max-SNR over scan: median {np.median(mx):.2f}, 95% {np.percentile(mx,95):.2f}, fraction >= observed max {np.mean(mx>=snr[k]):.3f}')
# injection
di,ei,_,_=depth_for(P0,T0,inject=0.00101)
print(f'Injected 1.01 mmag (930 ppm) at nominal ephemeris: recovered {di*1e3:.3f} +- {ei*1e3:.3f}')
