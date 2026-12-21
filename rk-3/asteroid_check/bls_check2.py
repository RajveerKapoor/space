import numpy as np, glob
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
P0=14.114511; T0=2584.5203
ts=[];fs=[];es=[]
for s in (20,47,60):
    d=fits.open(glob.glob(f'hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s00{s}_tess_v1_lc.fits')[0])[1].data
    t=d['TIME']; f=d['PDCSAP_FLUX']; q=d['QUALITY']
    m=np.isfinite(t)&np.isfinite(f)&(q==0); t=t[m]; f=f[m]/np.nanmedian(f[m])
    cad=np.median(np.diff(t)); w=int(round(0.75/cad))|1
    r=f/median_filter(f,size=w,mode='nearest')-1
    mad=1.4826*np.median(np.abs(r)); k=r<4*mad
    ts.append(t[k]); fs.append(r[k]); es.append(np.full(k.sum(),mad))
t=np.concatenate(ts); f=np.concatenate(fs); e=np.concatenate(es)
ast=(t>1850.28)&(t<1850.60)
periods=np.exp(np.linspace(np.log(10),np.log(45),80000))
def search(mask,label):
    bls=BoxLeastSquares(t[mask],f[mask],dy=e[mask])
    res=bls.power(periods,[0.045,0.055,0.065],objective='likelihood')
    snr=res.depth/res.depth_err
    i=np.argmax(snr)
    win=np.abs(periods-P0)<0.003; jj=np.where(win)[0][np.argmax(snr[win])]
    # distinct peaks stronger than the 14.11 one
    above=np.sort(periods[snr>snr[jj]]); distinct=0; last=None
    for p in above:
        if last is None or p-last>0.02: distinct+=1
        last=p
    # empirical: distribution of peak heights -> percentile
    print(f'{label}: strongest P={periods[i]:.4f} d SNR={snr[i]:.2f}; near 14.1145 d: P={periods[jj]:.5f} SNR={snr[jj]:.2f} depth={res.depth[jj]*1e6:.0f}+-{res.depth_err[jj]*1e6:.0f} ppm, T0={res.transit_time[jj]:.3f}; distinct stronger peaks (10-45 d): {distinct}')
    return snr
s1=search(np.ones_like(t,bool),'All TESS data')
s2=search(~ast,'Asteroid crossing masked')
# also only S47 + S20 transit 2: same as masked. Inverted test
bls=BoxLeastSquares(t[~ast],-f[~ast],dy=e[~ast]); r=bls.power(periods,[0.045,0.055,0.065],objective='likelihood'); sn=r.depth/r.depth_err
print(f'Inverted light curve (masked): strongest SNR={np.nanmax(sn):.2f} at P={periods[np.nanargmax(sn)]:.4f}')
