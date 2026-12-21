import numpy as np, glob, time
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
secs=[]
for s in (20,47,60):
    d=fits.open(glob.glob(f'hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s00{s}_tess_v1_lc.fits')[0])[1].data
    t=d['TIME']; f=d['PDCSAP_FLUX']; q=d['QUALITY']
    m=np.isfinite(t)&np.isfinite(f)&(q==0); t=t[m]; f=f[m]/np.nanmedian(f[m])
    cad=np.median(np.diff(t)); w=int(round(0.75/cad))|1
    r=f/median_filter(f,size=w,mode='nearest')-1
    mad=1.4826*np.median(np.abs(r)); k=r<4*mad
    if s==20: k&=~((t>1850.28)&(t<1850.60))
    secs.append((t[k],r[k],np.full(k.sum(),mad)))
periods=np.exp(np.linspace(np.log(10),np.log(45),40000))
rng=np.random.default_rng(42)
def maxsnr(sign,shift):
    T=[];F=[];E=[]
    for t,r,e in secs:
        rr=sign*r
        if shift:
            k=rng.integers(len(rr)//10, len(rr)-len(rr)//10); rr=np.roll(rr,k)
        T.append(t);F.append(rr);E.append(e)
    T=np.concatenate(T);F=np.concatenate(F);E=np.concatenate(E)
    res=BoxLeastSquares(T,F,dy=E).power(periods,[0.045,0.055,0.065],objective='likelihood')
    return np.nanmax(res.depth/res.depth_err)
t0=time.time(); print('real (masked)',round(maxsnr(1,False),2), round(time.time()-t0,1),'s')
inv=[maxsnr(-1,True) for i in range(40)]
shf=[maxsnr(1,True) for i in range(40)]
inv=np.array(inv); shf=np.array(shf)
print('inverted+shifted: median max SNR %.2f, 90%% %.2f, frac>=6.09: %.2f'%(np.median(inv),np.percentile(inv,90),np.mean(inv>=6.09)))
print('shifted (not inverted): median max SNR %.2f, 90%% %.2f, frac>=6.09: %.2f'%(np.median(shf),np.percentile(shf,90),np.mean(shf>=6.09)))
print('frac>=7.97 (inv, shf):',np.mean(inv>=7.97),np.mean(shf>=7.97))
np.save('bls_null.npy',np.c_[inv,shf])
