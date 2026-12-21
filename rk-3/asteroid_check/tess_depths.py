import numpy as np, glob
from astropy.io import fits
P=14.114511; T0=2584.5203; T14=1.3172/24
ep={20:[-52,-51],47:[0,1],60:[25,26]}
def series():
    out=[]
    for s in (20,47,60):
        f=glob.glob(f'hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s00{s}_tess_v1_lc.fits')[0]
        d=fits.open(f)[1].data; q=d['QUALITY']
        for col in ('PDCSAP_FLUX','SAP_FLUX'):
            out.append((f'TESS-SPOC {col.split("_")[0]}',s,d['TIME'],d[col],q==0))
        f=glob.glob(f'hlsp/hlsp_qlp_tess_ffi_s00{s}-*llc.fits')
        if f:
            d=fits.open(f[0])[1].data; q=d['QUALITY']
            kc='KSPSAP_FLUX' if 'KSPSAP_FLUX' in d.columns.names else 'DET_FLUX'; out.append(('QLP '+kc.split('_')[0],s,d['TIME'],d[kc],q==0))
            out.append(('QLP SAP',s,d['TIME'],d['SAP_FLUX'],q==0))
        f=glob.glob(f'hlsp/hlsp_tars_tess_ffi_s00{s}-*lc.fits')
        if f:
            d=fits.open(f[0])[1].data
            out.append(('TARS',s,d['TIME'],d['FLUX'],np.ones(len(d),bool)))
    for s,f in ((47,'tessdata/tess2021364111932-s0047-0000000252947361-0218-s_lc.fits'),(47,'tessdata/tess2021364111932-s0047-0000000252947361-0218-a_fast-lc.fits')):
        d=fits.open(f)[1].data
        out.append(('SPOC '+('20-s' if 'fast' in f else '2-min')+' PDCSAP',s,d['TIME'],d['PDCSAP_FLUX'],d['QUALITY']==0))
    return out
def box(t,f,tc,win=0.5):
    m=np.isfinite(t)&np.isfinite(f)&(np.abs(t-tc)<win)
    x=t[m]-tc; y=f[m]/np.nanmedian(f[m]); intr=np.abs(x)<T14/2
    if intr.sum()<2 or (~intr).sum()<10: return np.nan, intr.sum()
    for it in range(3):
        A=np.vstack([np.ones_like(x),x,x**2,intr]).T
        c,*_=np.linalg.lstsq(A,y,rcond=None); r=y-A@c; s=1.4826*np.median(np.abs(r-np.median(r)))
        k=r<4*s
        x,y,intr=x[k],y[k],intr[k]
    A=np.vstack([np.ones_like(x),x,x**2,intr]).T
    c,*_=np.linalg.lstsq(A,y,rcond=None)
    return -c[3]*1e6, intr.sum()
rng=np.random.default_rng(0)
rows=[]
for name,s,t,f,good in series():
    t=np.array(t,float); f=np.array(f,float); f[~good]=np.nan
    tcs=[T0+n*P for n in ep[s]]
    deps=[box(t,f,tc) for tc in tcs]
    # empirical noise: random epochs within the sector away from transits
    tt=t[np.isfinite(f)]
    null=[]
    for i in range(600):
        tc=rng.uniform(tt.min()+0.5,tt.max()-0.5)
        if min(abs(tc-x) for x in tcs)<0.3: continue
        dd,n=box(t,f,tc)
        if np.isfinite(dd) and n>=max(2,0.6*max(1,deps[0][1] if np.isfinite(deps[0][0]) else 2)): null.append(dd)
    null=np.array(null); sig=1.4826*np.median(np.abs(null-np.median(null)))
    rows.append((name,s,deps,sig,len(null)))
    ds=' '.join(f'{d:6.0f}(n{n})' if np.isfinite(d) else '   n/a   ' for d,n in deps)
    print(f'{name:22s} S{s}: transits {ds} | empirical 1-transit sigma {sig:5.0f} ppm (from {len(null)} random epochs)')
