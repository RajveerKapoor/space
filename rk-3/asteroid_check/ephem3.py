# GJ 3426: refit ephemeris and duration from the three transits that remain once the asteroid transit is masked.
import numpy as np, glob, json
from astropy.io import fits
P0=14.114511; T00=2584.5203
win=[]
d=fits.open(glob.glob('hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s0020_tess_v1_lc.fits')[0])[1].data
t=d['TIME']; f=d['PDCSAP_FLUX']; q=d['QUALITY']; m=np.isfinite(t)&np.isfinite(f)&(q==0)&~((t>1850.28)&(t<1850.60))
t,f=t[m],f[m]
for tc in (T00-51*P0,):            # S20 transit 2 (epoch -51)
    k=np.abs(t-tc)<0.6; win.append(dict(name='S20 #2 (30 min)',t=t[k],y=f[k]/np.median(f[k]),texp=30/1440,n=-51))
d2=fits.open('tessdata/tess2021364111932-s0047-0000000252947361-0218-s_lc.fits')[1].data
m=np.isfinite(d2['PDCSAP_FLUX'])&(d2['QUALITY']==0); t2,f2=d2['TIME'][m],d2['PDCSAP_FLUX'][m]
for n in (0,1):
    tc=T00+n*P0; k=np.abs(t2-tc)<0.6; win.append(dict(name=f'S47 #{n+1} (2 min)',t=t2[k],y=f2[k]/np.median(f2[k]),texp=2/1440,n=n))
# per-window white noise from out-of-transit scatter, inflated by a time-averaging (beta) factor
for w in win:
    x=w['t']-(T00+w['n']*P0); oot=np.abs(x)>0.1
    A=np.vstack([np.ones_like(x),x,x**2]).T; c,*_=np.linalg.lstsq(A[oot],w['y'][oot],rcond=None); r=w['y'][oot]-A[oot]@c
    s1=np.std(r); nb=max(1,int(round((1.3/24)/np.median(np.diff(w['t'])))))
    rb=[np.mean(r[i:i+nb]) for i in range(0,len(r)-nb,nb)]; beta=max(1.0,np.std(rb)/(s1/np.sqrt(nb))) if nb>1 else 1.0
    w['sig']=s1*beta; print(f"{w['name']}: {len(w['t'])} points, sigma {s1*1e6:.0f} ppm, beta {beta:.2f}")
def model(t,tc,T14,texp):
    # box transit (ingress ~3 min is negligible) integrated over the exposure
    ss=7; off=(np.arange(ss)-(ss-1)/2)/ss*texp
    return np.mean(np.abs((t[:,None]+off[None,:])-tc)<T14/2,axis=1).astype(float)
def chi2(P,T0,T14):
    # profile likelihood: quadratic baseline per window + one common depth, solved linearly
    blocks=[];ys=[];ws=[]
    nw=len(win); cols=[]
    X=[];Y=[];W=[]
    for i,w in enumerate(win):
        tc=T0+w['n']*P; x=w['t']-tc; mdl=model(w['t'],tc,T14,w['texp'])
        B=np.zeros((len(x),3*nw+1)); B[:,3*i]=1; B[:,3*i+1]=x; B[:,3*i+2]=x**2; B[:,-1]=-mdl
        X.append(B/w['sig']); Y.append(w['y']/w['sig'])
    X=np.vstack(X); Y=np.concatenate(Y); c,*_=np.linalg.lstsq(X,Y,rcond=None); r=Y-X@c
    return float(r@r), c[-1]
# null chi2 (no transit)
def chi2null():
    X=[];Y=[]
    for i,w in enumerate(win):
        x=w['t']-(T00+w['n']*P0); B=np.zeros((len(x),3*len(win))); B[:,3*i]=1; B[:,3*i+1]=x; B[:,3*i+2]=x**2
        X.append(B/w['sig']); Y.append(w['y']/w['sig'])
    X=np.vstack(X); Y=np.concatenate(Y); c,*_=np.linalg.lstsq(X,Y,rcond=None); r=Y-X@c; return float(r@r)
c0=chi2null()
Ps=P0+np.linspace(-0.004,0.004,81); Ts=T00+np.linspace(-0.08,0.08,81); Ds=np.array([0.6,0.8,1.0,1.2,1.317,1.4,1.6,1.8,2.1,2.4])/24
G=np.zeros((len(Ps),len(Ts),len(Ds))); Dep=np.zeros_like(G)
for a,P in enumerate(Ps):
    for b,T0 in enumerate(Ts):
        for e,D in enumerate(Ds):
            G[a,b,e],Dep[a,b,e]=chi2(P,T0,D)
i=np.unravel_index(np.argmin(G),G.shape); best=dict(P=Ps[i[0]],T0=Ts[i[1]],T14_h=Ds[i[2]]*24,depth_ppm=Dep[i]*1e6,dchi2=c0-G[i])
print('best:',{k:round(float(v),5) for k,v in best.items()})
L=np.exp(-(G-G.min())/2); L/=L.sum()
pP=L.sum(axis=(1,2)); pT=L.sum(axis=(0,2)); pD=L.sum(axis=(0,1))
def ms(x,p): mu=(x*p).sum(); return mu,np.sqrt(((x-mu)**2*p).sum())
mP,sP=ms(Ps,pP); mT,sT=ms(Ts,pT); cov=((Ps[:,None]-mP)*(Ts[None,:]-mT)*L.sum(axis=2)).sum()
print(f'P = {mP:.5f} +- {sP:.5f} d ; T0 = {mT:.4f} +- {sT:.4f} BTJD ; corr {cov/(sP*sT):+.2f}')
print('duration posterior (marginal over P,T0):',{f'{d*24:.2f}h':round(float(p),3) for d,p in zip(Ds,pD)})
print('depth at best per duration:',{f'{d*24:.2f}h':round(float(Dep[i[0],i[1],e]*1e6)) for e,d in enumerate(Ds)})
print('delta chi2 vs no transit, per duration (best P,T0):',{f'{d*24:.2f}h':round(float(c0-G[:,:,e].min()),1) for e,d in enumerate(Ds)})
# predicted windows with full P-T0 covariance
from astropy.time import Time
out=[]
for n in range(129,141):
    tc=mT+n*mP; s=np.sqrt(sT**2+(n*sP)**2+2*n*cov)
    tt=Time(tc+2457000,format='jd',scale='tdb').utc
    out.append((n,round(tc,4),tt.iso[:16],round(s*24,2)))
for o in out: print(o)
json.dump(dict(P=mP,sP=sP,T0=mT,sT=sT,cov=cov,best=best,pred=out,durpost={f'{d*24:.2f}':float(p) for d,p in zip(Ds,pD)}),open('ephem3.json','w'),indent=1,default=float)
