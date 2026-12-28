# per layer: extruded length whose centre line is > .42 mm from any centre line below (no overlap at all), longest continuous run, feature
import sys,numpy as np
from Lgeo3 import *; from scipy.spatial import cKDTree
for f in sys.argv[1:]:
    z=zipfile.ZipFile(B+f); _,L,_g=gcode(z); L=[l for l in L if l[7] not in('Custom','Brim')]; A=np.array([l[:6] for l in L]); ft=np.array([l[7] for l in L]); pv=None; R=[]
    for zz in np.unique(A[:,4]):
        i=np.flatnonzero(A[:,4]==zz); a,b=A[i,:2],A[i,2:4]; ln=np.hypot(*(b-a).T); m=np.maximum(1,np.ceil(ln/.15).astype(int)); r=np.repeat(np.arange(len(i)),m); t=(np.arange(len(r))-np.repeat(np.cumsum(m)-m,m)+.5)/m[r]; p=a[r]+(b-a)[r]*t[:,None]; w=(ln/m)[r]
        if pv is not None:
            d=pv.query(p,distance_upper_bound=5)[0]; u=d>.42
            if u.any():
                # runs
                e=np.flatnonzero(np.diff(np.r_[0,u.astype(int),0])); best=max(zip(e[::2],e[1::2]),key=lambda q:w[q[0]:q[1]].sum()); R.append((round(float(w[u].sum()),1),round(float(zz),1),round(float(w[best[0]:best[1]].sum()),1),round(float(min(d[u].max(),5)),2),p[best[0]].round(1).tolist(),{str(k):round(float(w[u&(ft[i][r]==k)].sum()),1) for k in np.unique(ft[i][r][u])}))
        pv=cKDTree(p)
    print('=====',f); [print('  free length',q[0],'z',q[1],'longest run',q[2],'max distance',q[3],'at',q[4],q[5]) for q in sorted(R,key=lambda q:-q[0])[:9]]
    print('  worst by distance:'); [print('   ',q) for q in sorted(R,key=lambda q:-q[3]*min(q[2],20))[:4]]
