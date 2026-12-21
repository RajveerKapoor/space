import numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
import astropy.units as u
d=pd.read_csv('orbits_all.csv')
k=0.01720209895; eps=np.radians(23.4392911)
def kep2xyz(a,e,i,O,w,M):
    E=M.copy()
    for _ in range(30): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    xp=a*(np.cos(E)-e); yp=a*np.sqrt(1-e**2)*np.sin(E)
    cO,sO,ci,si,cw,sw=np.cos(O),np.sin(O),np.cos(i),np.sin(i),np.cos(w),np.sin(w)
    x=(cO*cw-sO*sw*ci)*xp+(-cO*sw-sO*cw*ci)*yp
    y=(sO*cw+cO*sw*ci)*xp+(-sO*sw+cO*cw*ci)*yp
    z=(sw*si)*xp+(cw*si)*yp
    return np.vstack([x,y,z])
a=d.semi_major_axis.values; e=d.eccentricity.values; inc=d.inclination.values; O=d.long_asc_node.values; w=d.arg_perihelion.values; M0=d.mean_anomaly.values
ep=d.osc_epoch.values+2455197.5
# frame check: elements at epoch vs h_state_vector
sv=np.array([[float(x) for x in s.strip('()').split(',')] for s in d.h_state_vector.values])
r_ecl=kep2xyz(a[:3],e[:3],inc[:3],O[:3],w[:3],M0[:3])
r_eq=np.vstack([r_ecl[0],np.cos(eps)*r_ecl[1]-np.sin(eps)*r_ecl[2],np.sin(eps)*r_ecl[1]+np.cos(eps)*r_ecl[2]])
print('elements->eq xyz',r_eq.T[:2]); print('state vector    ',sv[:2,:3])
def radec(jd):
    n=k/a**1.5; M=M0+n*(jd-ep)
    r=kep2xyz(a,e,inc,O,w,np.mod(M,2*np.pi))
    r=np.vstack([r[0],np.cos(eps)*r[1]-np.sin(eps)*r[2],np.sin(eps)*r[1]+np.cos(eps)*r[2]])  # helio equatorial
    t=Time(jd,format='jd',scale='tdb')
    with solar_system_ephemeris.set('builtin'):
        E=get_body_barycentric('earth',t).xyz.to(u.au).value; Sn=get_body_barycentric('sun',t).xyz.to(u.au).value
    g=r+(Sn-E)[:,None]; D=np.linalg.norm(g,axis=0)
    ra=np.degrees(np.arctan2(g[1],g[0]))%360; dec=np.degrees(np.arcsin(g[2]/D))
    return ra,dec,D,np.linalg.norm(r,axis=0)
jd=2457000+1850.474
ra1,de1,D1,R1=radec(jd-1/24); ra2,de2,D2,R2=radec(jd+1/24)
ra,de,D,R=radec(jd)
tra,tde=106.8934,48.6895
sep=np.degrees(np.arccos(np.clip(np.sin(np.radians(de))*np.sin(np.radians(tde))+np.cos(np.radians(de))*np.cos(np.radians(tde))*np.cos(np.radians(ra-tra)),-1,1)))
dra=((ra2-ra1+180)%360-180)/2*np.cos(np.radians(de))*3600; dde=(de2-de1)/2*3600
o=np.argsort(sep)[:25]
print('observed track: RA rate -26.1"/h, Dec rate -8.9"/h, T~16.7')
for j in o:
    print(f"{d.number_mp.values[j]:7d} {d.denomination.values[j]:14s} sep {sep[j]:6.3f} deg  rate RA {dra[j]:+6.1f} Dec {dde[j]:+6.1f} \"/h  r {R[j]:.2f} D {D[j]:.2f} a {a[j]:.2f} i {np.degrees(inc[j]):.1f}")
