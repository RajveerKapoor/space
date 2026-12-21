import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
P=14.114511; T0=2584.5203; T14=1.3172/24; tc=T0-52*P
h=fits.open('hlsp/hlsp_tess-spoc_tess_phot_0000000252947361-s0020_tess_v1_tp.fits')
d=h[1].data; ap=h[2].data; inap=(ap&2)>0
t=d['TIME']; F=d['FLUX']; B=d['FLUX_BKG']; q=d['QUALITY']; good=(q==0)|(q==512)
m=good&(np.abs(t-tc)<0.6)
sap=np.nansum(np.where(inap,F,0),axis=(1,2)); bk=np.nansum(np.where(inap,B,0),axis=(1,2))
star=np.nanmedian(sap[m])
ref=np.nanmedian(F[good&(np.abs(t-tc)>0.3)&(np.abs(t-tc)<0.8)],axis=0)
fig=plt.figure(figsize=(11,6.2),dpi=150)
ax1=fig.add_axes([0.07,0.56,0.55,0.38]); ax2=fig.add_axes([0.07,0.11,0.55,0.38],sharex=ax1)
x=(t[m]-tc)*24
ax1.plot(x,(sap[m]/star-1)*1e6,'o-',ms=3.5,lw=0.8,color='#1f4e79')
ax1.axvspan(-T14/2*24,T14/2*24,color='#d9d9d9',zorder=0,label='predicted transit')
ax1.axvspan(-0.24*24,0.034*24,color='#f4b183',alpha=0.35,zorder=0,label='asteroid on the stamp')
ax1.axhline(0,color='k',lw=0.5); ax1.set_ylabel('Aperture flux, background-subtracted (ppm)'); ax1.legend(loc='lower left',fontsize=8,frameon=False)
ax1.set_title('GJ 3426, Sector 20 event at BTJD 1850.566: asteroid (244436) 2002 RT7 crossing the pixel stamp',fontsize=10,loc='left')
ax2.plot(x,(bk[m]-np.nanmedian(bk[m])),'o-',ms=3.5,lw=0.8,color='#c55a11')
ax2.axvspan(-T14/2*24,T14/2*24,color='#d9d9d9',zorder=0)
ax2.axhline(0,color='k',lw=0.5); ax2.set_ylabel('Background subtracted\nfrom aperture (e$^-$/s, change)'); ax2.set_xlabel('Hours from predicted mid-transit (BTJD %.4f)'%tc)
ax1.tick_params(labelbottom=False)
# pixel track panel
ax3=fig.add_axes([0.67,0.14,0.25,0.78])
track=[]
for i in np.where(m&(t>tc-0.25)&(t<tc+0.04))[0]:
    diff=F[i]-ref; dd=diff.copy(); dd[0:2,0:2]=np.nan
    j=np.nanargmax(dd); y,xx=np.unravel_index(j,dd.shape); track.append((xx,y,(t[i]-tc)*24))
img=np.log10(np.clip(ref,1,None))
ax3.imshow(img,origin='lower',cmap='Greys')
yy,xxp=np.where(inap); ax3.scatter(xxp,yy,marker='s',s=130,facecolors='none',edgecolors='#1f4e79',lw=1.2,label='photometric aperture')
tr=np.array(track); sc=ax3.scatter(tr[:,0],tr[:,1],c=tr[:,2],cmap='autumn',s=40,edgecolors='k',lw=0.4,zorder=5,label='brightest residual pixel')
cb=fig.colorbar(sc,ax=ax3,fraction=0.046,pad=0.02); cb.set_label('hours from mid-transit',fontsize=8)
ax3.set_title('Moving source in the pixel stamp',fontsize=10,loc='left'); ax3.legend(loc='upper left',fontsize=7,frameon=True)
ax3.set_xlabel('column (pixel)'); ax3.set_ylabel('row (pixel)')
import sys; out=sys.argv[1] if len(sys.argv)>1 else 'fig_gj3426_asteroid.pdf'; fig.savefig(out)
print('saved', track)
