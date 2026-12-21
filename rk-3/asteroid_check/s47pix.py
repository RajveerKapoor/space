import numpy as np
from astropy.io import fits
P=14.114511; T0=2584.5203; T14=1.3172/24
def load(f):
    h=fits.open(f); d=h[1].data; ap=h[2].data
    return d['TIME'],d['FLUX'],d['FLUX_BKG'],d['QUALITY'],ap
def depth(t,y,tc,win=0.4):
    m=np.isfinite(y)&(np.abs(t-tc)<win); x=t[m]-tc; yy=y[m]/np.nanmedian(y[m]); intr=np.abs(x)<T14/2
    for it in range(3):
        A=np.vstack([np.ones_like(x),x,x**2,intr]).T; c,*_=np.linalg.lstsq(A,yy,rcond=None); r=yy-A@c; s=1.4826*np.median(np.abs(r)); k=r<4*s; x,yy,intr=x[k],yy[k],intr[k]
    A=np.vstack([np.ones_like(x),x,x**2,intr]).T; c,*_=np.linalg.lstsq(A,yy,rcond=None); r=yy-A@c
    cov=np.linalg.inv(A.T@A)*np.var(r); return -c[3]*1e6, np.sqrt(cov[3,3])*1e6
for f,lab in [('tessdata/tess2021364111932-s0047-0000000252947361-0218-s_tp.fits','2-min'),('tessdata/tess2021364111932-s0047-0000000252947361-0218-a_fast-tp.fits','20-s')]:
    t,F,B,q,ap=load(f); good=(q==0)
    ny,nx=ap.shape; yy,xx=np.mgrid[:ny,:nx]
    spoc=(ap&2)>0
    med=np.nanmedian(F[good],axis=0); mm=np.where(spoc,med,-np.inf); ty,tx=np.unravel_index(np.nanargmax(mm),med.shape); print('  median image row max per pixel (top 5):',sorted([(round(float(med[a,b])),b,a) for a in range(ny) for b in range(nx)],reverse=True)[:5])
    r=np.hypot(yy-ty,xx-tx)
    ann=(r>=4)&(r<7)&~spoc
    print(f'== {lab}: stamp {ny}x{nx}, SPOC aperture {spoc.sum()} px, star at ({tx},{ty}), annulus {ann.sum()} px')
    for n in (0,1):
        tc=T0+n*P
        res=[]
        for name,apm in (('SPOC ap',spoc),('r<1.5',r<1.5),('r<2.2',r<2.2),('r<3',r<3)):
            sap_spoc=np.nansum(np.where(apm,F,0),axis=(1,2))  # SPOC bkg-subtracted
            own_bkg=np.nanmedian(np.where(ann,F+B,np.nan).reshape(len(t),-1),axis=1)
            raw=np.nansum(np.where(apm,F+B,0),axis=(1,2))
            sap_own=raw-apm.sum()*own_bkg
            y1=np.where(good,sap_spoc,np.nan); y2=np.where(good,sap_own,np.nan); y3=np.where(good,raw,np.nan)
            d1=depth(t,y1,tc); d2=depth(t,y2,tc); d3=depth(t,y3,tc)
            res.append(f'{name}: SPOCbkg {d1[0]:5.0f}±{d1[1]:.0f}, ownbkg {d2[0]:5.0f}±{d2[1]:.0f}, raw {d3[0]:5.0f}')
        print(f'  transit {n} (BTJD {tc:.3f}):'); [print('     ',x) for x in res]
        # moving sources: residual images in +-0.3 d (bin 10 cadences for 2-min)
        refm=good&(np.abs(t-tc)>0.35)&(np.abs(t-tc)<1.0)
        ref=np.nanmedian(F[refm],axis=0); noise=1.4826*np.nanmedian(np.abs(F[refm]-ref),axis=0)
        nb=10 if lab=='2-min' else 60
        idx=np.where(good&(np.abs(t-tc)<0.3))[0]
        hits=[]
        for k in range(0,len(idx)-nb,nb):
            ii=idx[k:k+nb]; img=np.nanmean(F[ii],axis=0)-ref; z=img/(noise/np.sqrt(nb)); z[r<1.5]=np.nan
            j=np.nanargmax(z); py,px=np.unravel_index(j,z.shape)
            if z[py,px]>8: hits.append((round(float(np.mean(t[ii])-tc)*24,1),int(px),int(py),round(float(z[py,px]),1)))
        print('     residual sources (h, x, y, z>8):',hits[:25])
