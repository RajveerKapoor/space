import glob, numpy as np, warnings
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from photutils.detection import DAOStarFinder
from scipy.spatial import cKDTree
warnings.filterwarnings('ignore')
FILES=sorted(glob.glob('/tmp/rk3/fits/*.fz'))
x0,x1,y0,y1,XT,YT=np.load('crop_box.npy').astype(int)
TX,TY=XT-x0+0.47, YT-y0+0.31
RAP,RIN,ROUT=14.0,22.0,34.0
OUT='/tmp/rk3/work/lc5.csv'
def read(i):
    with fits.open(FILES[i], memmap=False) as h:
        hdr=h['SCI'].header
        d=h['SCI'].data[y0:y1, x0:x1].astype(np.float32)
        meta=dict(dateobs=hdr.get('DATE-OBS'), bjd=float(hdr.get('BJD_TDB')), airmass=hdr.get('AIRMASS'),
                  fwhm=hdr.get('FWHMASEC'), skyidx=hdr.get('SKYLEVEL'), sunalt=hdr.get('SUNALT'))
    return d, meta
def centroid(d,x,y,half=30):
    xi,yi=int(round(x)),int(round(y))
    st=d[yi-half:yi+half+1, xi-half:xi+half+1].astype(float)
    b=np.median(st); w=np.clip(st-b,0,None)
    if w.sum()<=0: return None
    yy,xx=np.mgrid[0:st.shape[0],0:st.shape[1]]
    return xi-half+(w*xx).sum()/w.sum(), yi-half+(w*yy).sum()/w.sum()
d0,m0=read(0)
mean,med0,std0=sigma_clipped_stats(d0,sigma=3.0)
s0=DAOStarFinder(fwhm=9.0,threshold=8*std0)(d0-med0)
det0=np.column_stack([np.asarray(s0['xcentroid'],float),np.asarray(s0['ycentroid'],float),np.asarray(s0['peak'],float)])
sel=np.array([(x,y,pk) for x,y,pk in det0 if 300<pk<1500 and ROUT+5<x<d0.shape[1]-ROUT-5 and ROUT+5<y<d0.shape[0]-ROUT-5])
t=cKDTree(sel[:,:2]); dnn,_=t.query(sel[:,:2],k=2); sel=sel[dnn[:,1]>50]
refxy=sel[:,:2].astype(float)
cand=[(x,y,pk) for x,y,pk in sel if np.hypot(x-TX,y-TY)>200]
gx,gy,gp=max(cand,key=lambda q:q[2])
print('guide',round(gx),round(gy),round(gp),'nref',len(refxy),'target',round(TX),round(TY),flush=True)
g0=centroid(d0,gx,gy); cg=(gx,gy)
open(OUT,'w').write('i,date,bjd,med,std,ncomp,dx,dy,tflux,terr,tsky\n')
for i in range(len(FILES)):
    d,meta=read(i)
    g=centroid(d,g0[0]+(cg[0]-gx), g0[1]+(cg[1]-gy)) if i>0 else g0
    if g is None: print(i,'fail'); continue
    cg=g; dx,dy=g[0]-g0[0], g[1]-g0[1]
    tp=np.array([TX+dx,TY+dy]); tc=centroid(d,tp[0],tp[1],half=13)
    if tc is not None and abs(tc[0]-tp[0])<7 and abs(tc[1]-tp[1])<7: tp=np.array(tc)
    mean,med,std=sigma_clipped_stats(d,sigma=3.0)
    pos=refxy+np.array([dx,dy])
    ap=CircularAperture(pos,r=RAP); an=CircularAnnulus(pos,r_in=RIN,r_out=ROUT)
    ph=aperture_photometry(d-med,[ap,an]); nap=ap.area; nan=an.area
    flux=np.asarray(ph['aperture_sum_0'],float)-np.asarray(ph['aperture_sum_1'],float)/nan*nap
    tph=aperture_photometry(d-med,[CircularAperture([tp],r=RAP),CircularAnnulus([tp],r_in=RIN,r_out=ROUT)])
    tf=float(tph['aperture_sum_0'][0])-float(tph['aperture_sum_1'][0])/nan*nap
    tsky=float(tph['aperture_sum_1'][0])/nan
    terr=float(np.sqrt(abs(tf)+nap*(med+std**2)+nap**2/nan*(med+std**2)))
    np.savez_compressed(f'/tmp/rk3/work/p5_{i:03d}.npz',flux=flux,tflux=tf,terr=terr,tpos=tp,med=med,std=std,sky=tsky,shift=[dx,dy],refxy=refxy)
    with open(OUT,'a') as fh: fh.write(f"{i},{meta['dateobs']},{meta['bjd']},{med:.4f},{std:.4f},{len(flux)},{dx:.2f},{dy:.2f},{tf:.2f},{terr:.2f},{tsky:.2f}\n")
    print(i,meta['dateobs'][11:19],'d=(%.1f,%.1f)'%(dx,dy),'med=%.1f tflux=%.0f+-%.0f'%(med,tf,terr),flush=True)
