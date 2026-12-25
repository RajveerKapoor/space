import numpy as np, json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.time import Time
N=71
d=[np.load(f'/tmp/rk3/work/p5_{i:03d}.npz') for i in range(N)]
rows=[l.strip().split(',') for l in open('lc5.csv').read().strip().split('\n')[1:]]
dates=[r[1] for r in rows]; bjds=np.array([float(r[2]) for r in rows])
tf=np.array([float(x['tflux']) for x in d]); te=np.array([float(x['terr']) for x in d])
F=np.array([x['flux'] for x in d]); med=np.array([float(x['med']) for x in d]); std=np.array([float(x['std']) for x in d])
sky=np.array([float(x['sky']) for x in d])
Fn=F/np.median(F,axis=0); sc=np.nanstd(Fn,axis=0)
good=np.isfinite(sc)&(sc<np.median(sc)*3)&(np.median(F,axis=0)>0)
w=1/np.maximum(sc,1e-4)**2
ens=np.nansum(Fn[:,good]*w[good],axis=1)/np.nansum(w[good])
rel=tf/ens; rel=rel/np.median(rel); erel=np.abs(te/tf)
t=Time(bjds,format='jd',scale='tdb'); utc=t.utc.datetime
rms=np.std(rel); mad=np.median(np.abs(rel-np.median(rel)))*1.4826
chi2=np.sum(((rel-np.mean(rel))/erel)**2)/(N-1)
dt=np.median(np.diff(bjds))*24*60; T14=86.0; nbin=int(round(T14/dt))
lim3=3*np.std(rel)/np.sqrt(N/nbin)
st=dict(n=N,ncomp=int(good.sum()),rms=float(rms),rms_mmag=float(rms*1085.7),mad_mmag=float(mad*1085.7),
        mederr_mmag=float(np.median(erel)*1085.7),chi2=float(chi2),dt_min=float(dt),nbin=nbin,
        lim3_ppm=float(lim3*1e6),tstart=str(utc[0]),tend=str(utc[-1]),
        tstart_bjd=float(bjds[0]),tend_bjd=float(bjds[-1]),sky0=float(sky[0]),sky1=float(sky[-1]))
json.dump(st,open('stats.json','w'),indent=1); print(json.dumps(st,indent=1))
np.savez('lc_final.npz',rel=rel,erel=erel,bjds=bjds,sky=sky,med=med,std=std)
# light curve figure
fig,ax=plt.subplots(2,1,figsize=(9,6),sharex=True,gridspec_kw={'height_ratios':[3,1]})
x=np.array([(b-bjds[0])*24*60 for b in bjds])
ax[0].errorbar(x,(rel-1)*1e6,yerr=erel*1e6,fmt='o',ms=4,lw=0.8,color='k')
ax[0].axhline(0,color='0.6',lw=0.8)
ax[0].axvspan(x[0]-45,x[0]-1,color='tab:blue',alpha=0.12)
ax[0].text(0.03,0.06,'predicted transit 09:48-11:14 UTC\n(ends before these data start)',color='tab:blue',fontsize=8,transform=ax[0].transAxes,ha='left')
ax[0].set_ylabel('relative flux (ppm)'); ax[0].set_title('TIC 4301086 - NextAstro aro1, 18 Dec 2026, ip, 60 s')
ax[1].plot(x,med,'s-',ms=3,color='tab:orange'); ax[1].set_ylabel('sky (ADU/pix)'); ax[1].set_xlabel('minutes from first frame (11:48:07 UTC)')
plt.tight_layout(); plt.savefig('lc_tic4301086.png',dpi=150); print('fig saved')
# finder chart
x0,x1,y0,y1,XT,YT=np.load('crop_box.npy').astype(int)
with fits.open(sorted(__import__('glob').glob('/tmp/rk3/fits/*.fz'))[0],memmap=False) as h:
    H=600
    img=h['SCI'].data[YT-H:YT+H, XT-H:XT+H].astype(float)
ref=d[0]['refxy']; tp=d[0]['tpos']
fig,ax=plt.subplots(figsize=(8,8))
lo,hi=np.percentile(img,[5,99.5])
ax.imshow(img,cmap='gray',origin='lower',vmin=lo,vmax=hi,extent=[0,2*H,0,2*H])
tpx,tpy=tp[0]+x0-(XT-H),tp[1]+y0-(YT-H)
ax.plot(tpx,tpy,'o',ms=26,mfc='none',mec='tab:red',mew=1.8)
ax.text(tpx+26,tpy+26,'TIC 4301086',color='yellow',fontsize=11)
for k,(rx,ry) in enumerate(ref):
    if 0<=rx+x0-(XT-H)<2*H and 0<=ry+y0-(YT-H)<2*H:
        ax.plot(rx+x0-(XT-H),ry+y0-(YT-H),'o',ms=26,mfc='none',mec='tab:cyan',mew=1.2)
ax.set_title('TIC 4301086 field, i band, 1200x1200 px = 10.5\' x 10.5\', 18 Dec 2026 11:48 UTC\nred: target   cyan: comparison stars used')
ax.set_xlabel('pixel (0.528"/pix)'); ax.set_ylabel('pixel'); ax.set_xlim(0,2*H); ax.set_ylim(0,2*H)
plt.tight_layout(); plt.savefig('finder_tic4301086.png',dpi=150); print('finder saved')
