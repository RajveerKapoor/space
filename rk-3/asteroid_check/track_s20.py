# Sky track of the moving source in the TESS-SPOC Sector 20 pixel stamp of GJ 3426 (TIC 252947361).
import numpy as np, glob
from astropy.io import fits
from astropy.wcs import WCS
h=fits.open(glob.glob('hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s0020_tess_v1_tp.fits')[0])
d=h[1].data; t=d['TIME']; F=d['FLUX']; q=d['QUALITY']; w=WCS(h[2].header); tc=1850.5657
good=np.isfinite(t)&(q==0); oot=good&(np.abs(t-tc)>0.5)&(np.abs(t-tc)<1.5)
ref=np.nanmedian(F[oot],axis=0); noise=1.4826*np.nanmedian(np.abs(F[oot]-ref),axis=0)+1e-3
ny,nx=ref.shape; yy,xx=np.mgrid[:ny,:nx]; sy,sx=np.unravel_index(np.nanargmax(ref),ref.shape)
pts=[]
for i in np.where(good&(np.abs(t-tc)<0.45))[0]:
    z=(F[i]-ref)/noise; z[np.hypot(yy-sy,xx-sx)<1.5]=np.nan
    py,px=np.unravel_index(np.nanargmax(z),z.shape)
    if z[py,px]>6:
        y0,y1,x0,x1=max(py-1,0),min(py+2,ny),max(px-1,0),min(px+2,nx)
        sub=np.clip(F[i][y0:y1,x0:x1]-ref[y0:y1,x0:x1],0,None); Y,X=np.mgrid[y0:y1,x0:x1]
        cx=(sub*X).sum()/sub.sum(); cy=(sub*Y).sum()/sub.sum(); ra,dec=w.pixel_to_world_values(cx,cy)
        pts.append((t[i],cx,cy,float(ra),float(dec),float(z[py,px]),float(sub.sum())))
np.save('track_s20.npy',np.array(pts)); print(np.array(pts))
