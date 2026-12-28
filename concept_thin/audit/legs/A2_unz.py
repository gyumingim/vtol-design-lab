import sys,numpy as np
from Lgeo3 import *; from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
for f,z0s in(('3mf/p4.3mf',(7.2,7.4,7.6)),('3mf/p2.3mf',(10.6,10.8,11.0,11.4,11.6,12.8)),('3mf/p3.3mf',(176.2,216.2))):
    z=zipfile.ZipFile(B+f); _,L,_g=gcode(z); L=[l for l in L if l[7] not in('Custom','Brim')]; A=np.array([l[:6] for l in L]); ft=np.array([l[7] for l in L])
    def pts(zz):
        i=np.flatnonzero(abs(A[:,4]-zz)<.01); a,b=A[i,:2],A[i,2:4]; ln=np.hypot(*(b-a).T); m=np.maximum(1,np.ceil(ln/.15).astype(int)); r=np.repeat(np.arange(len(i)),m); t=(np.arange(len(r))-np.repeat(np.cumsum(m)-m,m)+.5)/m[r]; return a[r]+(b-a)[r]*t[:,None],(ln/m)[r],ft[i][r]
    fig,axs=plt.subplots(1,len(z0s),figsize=(9*len(z0s),8))
    for zz,ax in zip(z0s,np.ravel(axs)):
        p,w,F=pts(zz); q,_,_=pts(zz-.2); d=cKDTree(q).query(p)[0]; dd,j=cKDTree(p).query(p,k=1)
        print(f,'z',zz,'length',round(w.sum()),'mm; distance bands mm: <.25',round(w[d<.25].sum()),'.25-.42',round(w[(d>=.25)&(d<.42)].sum()),'.42-.6',round(w[(d>=.42)&(d<.6)].sum()),'.6-1',round(w[(d>=.6)&(d<1)].sum()),'1-2',round(w[(d>=1)&(d<2)].sum()),'>2',round(w[d>=2].sum()),flush=True)
        ax.plot(*q.T,'.',ms=.6,c='.75'); s=ax.scatter(*p.T,s=2,c=np.clip(d,0,1.5),cmap='jet'); u=d>.42; 
        if u.any(): ax.set_xlim(p[u][:,0].min()-4,p[u][:,0].max()+4); ax.set_ylim(p[u][:,1].min()-4,p[u][:,1].max()+4)
        ax.set_aspect('equal'); ax.set_title(f'{f} z {zz}')
    fig.savefig('unz_'+f[4:6]+'.png',dpi=70); plt.close(fig)
