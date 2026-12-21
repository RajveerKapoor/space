# For each candidate transit: TESS-SPOC FFI light curve, background (SAP_BKG) residual in transit vs a local quadratic,
# expressed in ppm of the star's flux, with an empirical sigma from the same window shifted off-transit.
import numpy as np, json, sys, os, urllib.request
from astropy.io import fits
def url(tic,s):
    t=f'{int(tic):016d}'; p='/'.join([t[i:i+4] for i in range(0,16,4)])
    return f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{p}/hlsp_tess-spoc_tess_phot_{t}-s{s:04d}_tess_v1_lc.fits'
def get(tic,s):
    out=f'spoc/tic{tic}_s{s}.fits'
    if not os.path.exists(out):
        try: urllib.request.urlretrieve(url(tic,s),out)
        except Exception as e: print('   no TESS-SPOC lc',tic,s,str(e)[:60]); return None
    return out
def boxfit(t,y,tc,D,win):
    m=np.isfinite(y)&(np.abs(t-tc)<win); x=t[m]-tc; yy=y[m]; intr=np.abs(x)<D/2
    if intr.sum()<1 or (~intr).sum()<8: return np.nan
    A=np.vstack([np.ones_like(x),x,x**2,intr]).T; c,*_=np.linalg.lstsq(A,yy,rcond=None); return c[3]
def analyse(tic,s,tc,dur_h):
    f=get(tic,s)
    if f is None: return None
    d=fits.open(f)[1].data; t=d['TIME']; q=d['QUALITY']; sap=d['SAP_FLUX']; bkg=d['SAP_BKG']; pdc=d['PDCSAP_FLUX']
    g=np.isfinite(t)&np.isfinite(sap)&np.isfinite(bkg)&(q==0)
    t,sap,bkg,pdc=t[g],sap[g],bkg[g],pdc[g]
    D=dur_h/24; win=max(0.6,3*D); star=np.nanmedian(sap[np.abs(t-tc)<win])
    dep_pdc=-boxfit(t,pdc/np.nanmedian(pdc),tc,D,win)*1e6
    dep_raw=-boxfit(t,(sap+bkg)/star,tc,D,win)*1e6
    b=boxfit(t,bkg/star,tc,D,win)*1e6   # +ve = background over-estimated in transit -> spurious dip of that size
    # empirical scatter of the background statistic at off-transit epochs in the same sector
    nulls=[]
    for tt in np.arange(t.min()+win,t.max()-win,D*1.5):
        if abs(tt-tc)<2*win: continue
        v=boxfit(t,bkg/star,tt,D,win)
        if np.isfinite(v): nulls.append(v*1e6)
    nulls=np.array(nulls); sig=1.4826*np.median(np.abs(nulls-np.median(nulls))) if len(nulls)>10 else np.nan
    return dict(pdc=dep_pdc,raw=dep_raw,bkg=b,bsig=sig,n=int((np.abs(t-tc)<D/2).sum()))
if __name__=='__main__':
    out=[]
    for c in json.load(open(sys.argv[1])):
        print(f"== TIC {c['tic']} P={c['P']} dur={c['dur_h']} h, catalogue depth {c['depth']} ppm")
        for s,tc in c['transits']:
            if s>81: continue
            r=analyse(c['tic'],s,tc,c['dur_h'])
            if r is None: continue
            flag=' <-- background bump' if np.isfinite(r['bsig']) and r['bkg']>3*r['bsig'] and r['bkg']>0.3*c['depth'] else ''
            print(f"  S{s} {tc:9.3f} n_in={r['n']}: PDCSAP {r['pdc']:7.0f} | raw(SAP+BKG) {r['raw']:7.0f} | bkg in transit {r['bkg']:+7.0f} ppm (null sigma {r['bsig']:5.0f}){flag}"); sys.stdout.flush()
            out.append(dict(tic=c['tic'],sector=s,tc=tc,**{k:(float(v) if isinstance(v,(float,np.floating)) else v) for k,v in r.items()}))
    json.dump(out,open(sys.argv[2],'w'),indent=1)
