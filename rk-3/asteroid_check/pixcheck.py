import numpy as np
from astropy.io import fits
P=14.114511; T0=2584.5203; T14=1.3172/24
def run(sector, eps):
    h=fits.open(f'hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s00{sector}_tess_v1_tp.fits')
    d=h[1].data; ap=h[2].data; inap=(ap&2)>0
    t=d['TIME']; F=d['FLUX']; B=d['FLUX_BKG']; q=d['QUALITY']
    good=(q==0)|(q==512)
    sap=np.nansum(np.where(inap,F,0),axis=(1,2)); raw=np.nansum(np.where(inap,F+B,0),axis=(1,2)); bk=np.nansum(np.where(inap,B,0),axis=(1,2))
    for n in eps:
        tc=T0+n*P
        m=good&(np.abs(t-tc)<0.5)
        ref=np.nanmedian(F[good&(np.abs(t-tc)>0.3)&(np.abs(t-tc)<0.8)],axis=0)
        track=[]
        for i in np.where(m&(np.abs(t-tc)<0.3))[0]:
            diff=F[i]-ref; j=np.nanargmax(np.where(np.isfinite(diff),diff,-1e9)); y,x=np.unravel_index(j,diff.shape)
            if diff[y,x]>6: track.append((round(t[i]-tc,3),int(x),int(y),round(float(diff[y,x]),1)))
        out=[]
        for name,y in (('SAP(bkg-sub)',sap),('RAW(no bkg)',raw)):
            x=t[m]-tc; yy=y[m]/np.nanmedian(y[m]); intr=np.abs(x)<T14/2
            A=np.vstack([np.ones_like(x),x,x**2,intr]).T
            c,*_=np.linalg.lstsq(A,yy,rcond=None); out.append(f'{name} {-c[3]*1e6:6.0f} ppm')
        bx=t[m]-tc; intr=np.abs(bx)<T14/2
        print(f'S{sector} epoch {n} tc={tc:.4f}: '+'; '.join(out)+f'; bkg-in-aperture change during transit {np.nanmean(bk[m][intr])-np.nanmedian(bk[m][~intr]):+.1f} e/s (star {np.nanmedian(sap[m]):.0f})')
        print('   bright residual pixels (dt, x, y, e/s):', track[:20])
run(20,(-52,-51)); run(47,(0,1))
