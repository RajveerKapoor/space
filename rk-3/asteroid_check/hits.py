import numpy as np, sys
from astropy.io import fits
sys.argv=sys.argv
import astcheck2 as A
def show(tic,s,tc,dur_h,zthr=6):
    f=A.get_cut(tic,s); d=fits.open(f)[1].data; t=d['TIME']; F=d['FLUX'].astype(float); q=d['QUALITY']
    good=np.isfinite(t)&np.isfinite(np.nansum(F,axis=(1,2)))&(np.nanmax(F,axis=(1,2))>0)&((q&(1|2|4|8|32|128))==0)
    ny,nx=F.shape[1:]; yy,xx=np.mgrid[:ny,:nx]; cy,cx=(ny-1)/2,(nx-1)/2
    far=np.hypot(yy-cy,xx-cx)>4; bkg=np.nanmedian(F[:,far],axis=1); Fb=F-bkg[:,None,None]
    refm=good&(np.abs(t-tc)>0.6)&(np.abs(t-tc)<2.0); ref=np.nanmedian(Fb[refm],axis=0); noise=1.4826*np.nanmedian(np.abs(Fb[refm]-ref),axis=0)+1e-6
    med=np.nanmedian(Fb[good],axis=0); near=np.hypot(yy-cy,xx-cx)<2.5; ty,tx=np.unravel_index(np.nanargmax(np.where(near,med,-np.inf)),med.shape)
    print(f'TIC {tic} S{s} tc={tc} star at px ({tx},{ty}); cadence {np.nanmedian(np.diff(t))*1440:.1f} min')
    for i in np.where(good&(np.abs(t-tc)<0.4))[0][::1]:
        z=(Fb[i]-ref)/noise; z[0,:]=z[-1,:]=np.nan; z[:,0]=z[:,-1]=np.nan
        k=np.argsort(np.nan_to_num(z,nan=-1e9).ravel())[::-1][:3]
        pk=[(int(j%nx),int(j//nx),round(float(z.ravel()[j]),1)) for j in k]
        bk=bkg[i]; ap=np.nansum(Fb[i][np.hypot(yy-ty,xx-tx)<1.6])
        if pk[0][2]>zthr or abs(t[i]-tc)<dur_h/48: print(f'  {24*(t[i]-tc):+6.2f} h  bkg/px {bk:8.1f}  ap {ap:9.1f}  top px {pk}')
if __name__=='__main__':
    show(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]))
