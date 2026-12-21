import numpy as np, json, sys, os
from astropy.io import fits
from astroquery.mast import Tesscut, Catalogs
from astropy.coordinates import SkyCoord
_coords={}
def get_cut(tic,sector):
    out=f'cut/tic{tic}_s{sector}.fits'
    if os.path.exists(out): return out
    try:
        if tic not in _coords:
            r=Catalogs.query_criteria(catalog='TIC',ID=int(tic)); _coords[tic]=SkyCoord(float(r['ra'][0]),float(r['dec'][0]),unit='deg')
        m=Tesscut.download_cutouts(coordinates=_coords[tic],sector=sector,size=15,path='cut')
        os.rename(m['Local Path'][0],out); return out
    except Exception as e:
        print('  cutout failed',tic,sector,str(e)[:120]); return None
def analyse(tic,sector,tc,dur_h):
    f=get_cut(tic,sector)
    if f is None: return None
    d=fits.open(f)[1].data; t=d['TIME']; F=d['FLUX'].astype(float); q=d['QUALITY']
    good=np.isfinite(t)&np.isfinite(np.nansum(F,axis=(1,2)))&(np.nanmax(F,axis=(1,2))>0)&((q&(1|2|4|8|32|128))==0)
    ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; cy,cx=(ny-1)/2,(nx-1)/2
    # per-cadence background = median of pixels > 4 px from centre (robust to one moving source)
    far=np.hypot(yy-cy,xx-cx)>4
    bkg=np.nanmedian(F[:,far],axis=1); Fb=F-bkg[:,None,None]
    med=np.nanmedian(Fb[good],axis=0); near=np.hypot(yy-cy,xx-cx)<2.5
    ty,tx=np.unravel_index(np.nanargmax(np.where(near,med,-np.inf)),med.shape)
    r=np.hypot(yy-ty,xx-tx); ap=r<1.6
    sap=np.nansum(Fb[:,ap],axis=1)
    D=dur_h/24; m=good&(np.abs(t-tc)<max(0.5,3*D))
    x=t[m]-tc; y=sap[m]/np.nanmedian(sap[m]); intr=np.abs(x)<D/2
    if intr.sum()<1 or (~intr).sum()<8: return dict(dep=np.nan,err=np.nan,bk=np.nan,track=None,hits=[])
    for it in range(3):
        A=np.vstack([np.ones_like(x),x,x**2,intr]).T; c,*_=np.linalg.lstsq(A,y,rcond=None); res=y-A@c; s=1.4826*np.median(np.abs(res)); k=np.abs(res)<5*s; x,y,intr=x[k],y[k],intr[k]
    A=np.vstack([np.ones_like(x),x,x**2,intr]).T; c,*_=np.linalg.lstsq(A,y,rcond=None); res=y-A@c; cov=np.linalg.inv(A.T@A)*np.var(res)
    dep=-c[3]*1e6; err=np.sqrt(cov[3,3])*1e6
    star=np.nanmedian(sap[m]); xm=t[m]-tc; im=np.abs(xm)<D/2
    bk=(np.nanmean(bkg[m][im])-np.nanmedian(bkg[m][~im]))*ap.sum()/star*1e6 if im.sum() else np.nan
    # moving-source search on background-subtracted residual images
    refm=good&(np.abs(t-tc)>0.6)&(np.abs(t-tc)<2.0)
    ref=np.nanmedian(Fb[refm],axis=0); noise=1.4826*np.nanmedian(np.abs(Fb[refm]-ref),axis=0)+1e-6
    hits=[]
    for i in np.where(good&(np.abs(t-tc)<0.5))[0]:
        z=(Fb[i]-ref)/noise; z[r<1.6]=np.nan; z[0,:]=z[-1,:]=np.nan; z[:,0]=z[:,-1]=np.nan
        j=np.nanargmax(z); py,px=np.unravel_index(j,z.shape)
        if z[py,px]>7: hits.append((float(t[i]-tc),int(px),int(py),float(z[py,px])))
    track=None
    if len(hits)>=3:
        H=np.array(hits); A=np.vstack([np.ones(len(H)),H[:,0]]).T
        bx,_,_,_=np.linalg.lstsq(A,H[:,1],rcond=None); by,_,_,_=np.linalg.lstsq(A,H[:,2],rcond=None)
        rr=np.hypot(H[:,1]-A@bx,H[:,2]-A@by); speed=np.hypot(bx[1],by[1])/24
        moved=np.hypot(H[:,1].max()-H[:,1].min(),H[:,2].max()-H[:,2].min())
        if np.median(rr)<1.0 and moved>=2 and 0.2<speed<6:
            tt=np.linspace(H[:,0].min(),H[:,0].max(),200); dist=np.hypot(bx[0]+bx[1]*tt-tx,by[0]+by[1]*tt-ty); k=np.argmin(dist)
            track=dict(n=len(H),px_per_h=round(float(speed),2),closest_px=round(float(dist[k]),1),at_h=round(float(tt[k]*24),1))
    return dict(dep=dep,err=err,bk=bk,track=track,hits=len(hits))
if __name__=='__main__':
    for c in json.load(open(sys.argv[1])):
        print(f"== TIC {c['tic']} P={c['P']} dur={c['dur_h']} h, catalogue depth {c['depth']} ppm")
        for s,tc in c['transits']:
            r=analyse(c['tic'],s,tc,c['dur_h'])
            if r is None: continue
            print(f"  S{s} {tc:9.3f}: depth {r['dep']:7.0f} ± {r['err']:5.0f} ppm | bkg change {r['bk']:+7.0f} ppm | off-target residual cadences {r['hits']:3d} | moving track {r['track']}"); sys.stdout.flush()
