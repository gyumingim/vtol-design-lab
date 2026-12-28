"""Auditor's own FE of saddle block on the REAL extruded walls. python fe8.py F|R h [nofill] [nosleeve]"""
import sys,json,numpy as np,scipy.sparse.linalg as sl,time
from geo import *; from scipy.ndimage import label,correlate1d
c,h=sys.argv[1],float(sys.argv[2]); FILL='nofill' not in sys.argv; SLV='nosleeve' not in sys.argv
P=json.load(open(B+'params.json',encoding='utf8')); BO=P['legs']['bolt']; YP=32.5; YB=41.; LB=266.
z=zipfile.ZipFile(B+'3mf/10_블록.3mf'); M_,C_,I_=objs(z); _,L,_g=gcode(z); ms=z.read('Metadata/model_settings.config').decode(); si=z.read('Metadata/slice_info.config').decode(); nm='B8'+c
idn={y:int(x) for x,y in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"',si)}
oid=next(m[1] for m in re.finditer(r'<object id="(\d+)">(.*?)</object>',ms,re.S) if re.search(r'key="name" value="([^"]*)"',m[2])[1]==nm); p,cc,_=C_[oid][0]; v,q=M_[(p,cc)]; T=I_[oid]
d=np.load(B+f'out/{nm}.npz')['v']; pos=np.c_[d[:,0],-d[:,2],d[:,1]] if c=='F' else np.c_[d[:,0],d[:,2],-d[:,1]]; off=np.array([*(pos.min(0)+pos.max(0))[:2]/2,pos[:,2].min()]); vc=np.array([*(v.min(0)+v.max(0))[:2]/2,v[:,2].min()])
S=np.array([l[:6] for l in L if l[6]==idn[nm] and l[7]!='Brim']); W=v@T[:3]+T[3]; gx=np.r_[S[:,0],S[:,2]]; gy=np.r_[S[:,1],S[:,3]]; sh=np.array([(gx.min()+gx.max())/2-(W[:,0].min()+W[:,0].max())/2,(gy.min()+gy.max())/2-(W[:,1].min()+W[:,1].max())/2]); print('gcode shift vs mesh',sh.round(2),'g',round(S[:,5].sum()*1.24e-3,2))
Ri=np.linalg.inv(T[:3]); lay=.2
def back(P3): q=(P3-T[3])@Ri-vc+off; return np.c_[q[:,0],q[:,2],-q[:,1]] if c=='F' else np.c_[q[:,0],-q[:,2],q[:,1]]     # -> airplane x,y,z
n0=np.maximum(1,np.ceil(np.hypot(S[:,2]-S[:,0],S[:,3]-S[:,1])/(h/4)).astype(int)); r=np.repeat(np.arange(len(S)),n0); t=(np.arange(len(r))-np.repeat(np.cumsum(n0)-n0,n0)+.5)/n0[r]; a=S[:,:2]-sh; b=S[:,2:4]-sh; ln=np.maximum(np.hypot(*(b-a).T),1e-6); w=np.clip(S[:,5]/ln/lay,.2,.9); no=np.c_[-(b-a)[:,1],(b-a)[:,0]]/ln[:,None]
lo=d.min(0)-2*h; n=np.ceil((d.max(0)+2*h-lo)/h).astype(int); D=np.zeros(n)
for o in(-.4,-.2,0,.2,.4):
  for dz in(-.05,-.15):
    p3=np.c_[a[r]+(b-a)[r]*t[:,None]+no[r]*(o*w[r])[:,None],S[r,4]+dz]; j=np.floor((back(p3)-lo)/h).astype(int); ok=((j>=0)&(j<n)).all(1); np.add.at(D,tuple(j[ok].T),(S[r,5]/n0[r]/10)[ok])

import collections
print(nm,'features',collections.Counter(S0:=[l[7] for l in L if l[6]==idn[nm]]))
AW=back(np.c_[(S[:,:2]+S[:,2:4])/2-sh,S[:,4]-.1]); print('part box',d.min(0).round(2),d.max(0).round(2)); print('gcode in airplane',AW.min(0).round(2),AW.max(0).round(2))
A0=back(np.c_[(S[:,:2]+S[:,2:4])/2,S[:,4]-.1]); print('without shift',A0.min(0).round(2),A0.max(0).round(2))
g_=S[:,5]*1.24e-3; out=((AW<d.min(0)-.3)|(AW>d.max(0)+.3)); print('g outside per axis',(out*g_[:,None]).sum(0).round(2)); print('T',T.round(3).tolist()); print('W box',W.min(0),W.max(0)); print('npz ext',np.ptp(d,axis=0),'mesh ext',np.ptp(v,axis=0))
fe=np.array([l[7] for l in L if l[6]==idn[nm] and l[7]!='Brim'])
for t_ in np.unique(fe): k=fe==t_; print(t_,round(g_[k].sum(),2),A0[k].min(0).round(1),A0[k].max(0).round(1))
