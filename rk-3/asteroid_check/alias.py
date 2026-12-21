import numpy as np, glob
from astropy.io import fits
P=14.114511; T0=2584.5203; T14=1.3172/24
data=[]
for s in (20,47,60):
    d=fits.open(glob.glob(f'hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s00{s}_tess_v1_lc.fits')[0])[1].data
    t=d['TIME']; f=d['PDCSAP_FLUX']; q=d['QUALITY']; m=np.isfinite(t)&np.isfinite(f)&(q==0)
    if s==20: m&=~((t>1850.28)&(t<1850.60))
    data.append((s,t[m],f[m]))
d2=fits.open('tessdata/tess2021364111932-s0047-0000000252947361-0218-s_lc.fits')[1].data
m=np.isfinite(d2['PDCSAP_FLUX'])&(d2['QUALITY']==0); two=(d2['TIME'][m],d2['PDCSAP_FLUX'][m])
def box(t,f,tc,dur):
    m=np.abs(t-tc)<0.4; x=t[m]-tc; y=f[m]/np.nanmedian(f[m]); intr=np.abs(x)<dur/2
    if intr.sum()<2 or (~intr).sum()<10 or (x.min()>-dur) or (x.max()<dur): return None
    A=np.vstack([np.ones_like(x),x,x**2,intr]).T; c,*_=np.linalg.lstsq(A,y,rcond=None); r=y-A@c
    cov=np.linalg.inv(A.T@A)*np.var(r); return -c[3]*1e6, np.sqrt(cov[3,3])*1e6
for k in (1,2,3,4):
    Pk=P/k; dur=T14/k**(1/3)
    rows=[]
    for s,t,f in data:
        if s==47: t,f=two
        n0=int(np.ceil((t.min()-T0)/Pk)); n1=int(np.floor((t.max()-T0)/Pk))
        for n in range(n0,n1+1):
            tc=T0+n*Pk; r=box(t,f,tc,dur)
            if r is None: continue
            known= (n % k == 0)
            rows.append((s,round(tc,3),known,r[0],r[1]))
    new=[x for x in rows if not x[2]]; old=[x for x in rows if x[2]]
    def comb(L):
        if not L: return (np.nan,np.nan,0)
        d=np.array([x[3] for x in L]); e=np.array([x[4] for x in L]); w=1/e**2
        return (np.sum(d*w)/w.sum(),1/np.sqrt(w.sum()),len(L))
    cn=comb(new); co=comb(old)
    print(f'P/{k} = {Pk:.4f} d: transits at the known epochs {co[0]:.0f}±{co[1]:.0f} ppm (n={co[2]}); at the NEW epochs this alias predicts {cn[0]:.0f}±{cn[1]:.0f} ppm (n={cn[2]})')
    if k>1: print('     new epochs:', [(x[0],x[1],round(x[3]),round(x[4])) for x in new])
