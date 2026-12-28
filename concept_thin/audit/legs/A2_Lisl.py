import sys,numpy as np
from Lgeo3 import *; from scipy.ndimage import distance_transform_edt as edt,label
q=.15; W=.21
for f in sys.argv[1:]:
    z=zipfile.ZipFile(B+f); _,L,_g=gcode(z); si=z.read('Metadata/slice_info.config').decode(); idn={int(x):y for x,y in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"',si)}
    A=np.array([l[:6] for l in L]); ft=np.array([l[7] for l in L]); ob=np.array([l[6] for l in L]); k=ft!='Custom'; A,ft,ob=A[k],ft[k],ob[k]; print('=====',f,idn,sorted(set(ft)))
    N=int(256/q)+2; pv=None; zs=np.unique(A[:,4]); n=0
    for zz in zs:
        i=np.flatnonzero(A[:,4]==zz); a,b=A[i,:2],A[i,2:4]; ln=np.hypot(*(b-a).T); m=np.maximum(1,np.ceil(ln/(q*.7)).astype(int)); r=np.repeat(np.arange(len(i)),m); t=(np.arange(len(r))-np.repeat(np.cumsum(m)-m,m)+.5)/m[r]; p=a[r]+(b-a)[r]*t[:,None]; g=np.zeros((N,N),bool); g[tuple(np.clip((p/q).round().astype(int),0,N-1).T)]=True
        lo=np.maximum((p.min(0)/q).astype(int)-12,0); hi=(p.max(0)/q).astype(int)+12; sl=tuple(slice(l,h) for l,h in zip(lo,hi)); D=edt(~g[sl])*q; S=np.zeros((N,N),bool); S[sl]=D<=W
        if pv is not None:
            lb,c=label(S,np.ones((3,3)))
            if c:
                hit=np.unique(lb[pv]); 
                for j in np.setdiff1d(np.arange(1,c+1),hit):
                    e=np.argwhere(lb==j); mid=e.mean(0)*q; near=np.abs(p-mid).max(1)<(np.ptp(e,axis=0).max()*q/2+.6); u=np.unique(i[r[near]]); jz=np.flatnonzero(zs==zz)[0]
                    dpv=float((edt(~pv[tuple(slice(max(0,int(m_/q)-60),int(m_/q)+60) for m_ in mid)])[tuple(min(60,int(m_/q)) for m_ in mid)])*q)
                    print('  ISLAND z',zz,'at',mid.round(1),'size',(np.ptp(e,axis=0)*q).round(2),'area',round(len(e)*q*q,2),'mm2; feat',sorted(set(ft[u])),'len',round(float(np.hypot(*(A[u,2:4]-A[u,:2]).T).sum()),1),'mm; gap to layer below',round(dpv,2),'obj',{idn.get(int(o),o) for o in ob[u]}); n+=1
        pv=S
    print('islands',n,'layers',len(zs),flush=True)
