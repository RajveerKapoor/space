import numpy as np, re
cols='BJD Mag e_Mag tExp DMag FWHM Ellip Airmass X Y Angle Sky Peak S V R F CM Corr_Mag'.split()
def hdr(f):
    h={}
    for line in open(f):
        if not line.startswith('#'): break
        m=re.match(r'#\s*(\S+)\s*=\s*(\S+)',line)
        if m: h[m.group(1)]=m.group(2)
    return h
out=[]
for ti,t in enumerate(('02','03')):
    f=f'mearth/LSPMJ0707+4841_tel{t}_2011-2022.txt'
    h=hdr(f); d=np.genfromtxt(f,comments='#'); d={c:d[:,i] for i,c in enumerate(cols)}
    kcm=float(h['null_cm']); kf=float(h['null_fwhm_k']); f0=float(h['null_fwhm_0'])
    print('tel',t,'null_cm',kcm,'fwhm_k',kf,'f0',f0)
    m=(d['DMag']>-0.5)&(d['FWHM']>1.5)&(d['FWHM']<8)&(d['Airmass']<2.0)&np.isfinite(d['Mag'])
    mag=d['Mag']-kcm*d['CM']-kf*(d['FWHM']-f0)
    b=d['BJD']
    # night id per telescope (local night: BJD floor at noon MST ~ JD .5+0.3)
    night=np.floor(b-0.2).astype(int)*10+ti
    # clip per night outliers
    keep=m.copy()
    for n in np.unique(night[m]):
        s=m&(night==n)
        med=np.median(mag[s]); mad=1.4826*np.median(np.abs(mag[s]-med))+1e-4
        keep[s]&=np.abs(mag[s]-med)<5*max(mad,0.003)
    # visit binning: group exposures within 4 min
    idx=np.where(keep)[0]; idx=idx[np.argsort(b[idx])]
    groups=[]; cur=[idx[0]]
    for i in idx[1:]:
        if (b[i]-b[cur[-1]])*1440<4 and night[i]==night[cur[-1]]: cur.append(i)
        else: groups.append(cur); cur=[i]
    groups.append(cur)
    for g in groups:
        g=np.array(g)
        w=1/d['e_Mag'][g]**2
        out.append((np.mean(b[g]), np.sum(mag[g]*w)/w.sum(), 1/np.sqrt(w.sum()), len(g), night[g][0], ti, np.mean(d['Airmass'][g]), np.mean(d['FWHM'][g]), np.mean(b[g][-1]-b[g][0])*1440))
    print('  kept',keep.sum(),'of',len(b),'visits',len(groups))
o=np.array(out); o=o[np.argsort(o[:,0])]
np.save('mearth/visits.npy',o)
# per-night residual scatter of visits
res=[]
for n in np.unique(o[:,4]):
    s=o[:,4]==n
    if s.sum()>=4: res.append(np.std(o[s,1]-np.median(o[s,1])))
print('visits',len(o),'median visit err (mmag)',np.median(o[:,2])*1e3,'median nightly visit rms (mmag)',np.median(res)*1e3, 'median exposures/visit',np.median(o[:,3]))
