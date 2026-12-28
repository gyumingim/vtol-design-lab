"""Auditor's own FE of saddle block on the REAL extruded walls. python fe8.py F|R h [nofill] [nosleeve]"""
import sys,json,numpy as np,scipy.sparse.linalg as sl,time
from geo import *; from scipy.ndimage import label,correlate1d
c,h=sys.argv[1],float(sys.argv[2]); FILL='nofill' not in sys.argv; SLV='nosleeve' not in sys.argv
P=json.load(open(B+'params.json',encoding='utf8')); BO=P['legs']['bolt']; YP=32.5; YB=41.; LB=266.
z=zipfile.ZipFile(B+'3mf/10_블록.3mf'); M_,C_,I_=objs(z); _,L,_g=gcode(z); ms=z.read('Metadata/model_settings.config').decode(); si=z.read('Metadata/slice_info.config').decode(); nm='B8'+c
idn={y:int(x) for x,y in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"',si)}
oid=next(m[1] for m in re.finditer(r'<object id="(\d+)">(.*?)</object>',ms,re.S) if re.search(r'key="name" value="([^"]*)"',m[2])[1]==nm); p,cc,tr_=C_[oid][0]; v,q=M_[(p,cc)]; TC=np.array((tr_ or '1 0 0 0 1 0 0 0 1 0 0 0').split(),float).reshape(4,3); v=v@TC[:3]+TC[3]; T=I_[oid]; print('component transform',tr_)
d=np.load(B+f'out/{nm}.npz')['v']; pos=np.c_[d[:,0],-d[:,2],d[:,1]] if c=='F' else np.c_[d[:,0],d[:,2],-d[:,1]]; off=np.array([*(pos.min(0)+pos.max(0))[:2]/2,pos[:,2].min()]); vc=np.array([*(v.min(0)+v.max(0))[:2]/2,v[:,2].min()])
S=np.array([l[:6] for l in L if l[6]==idn[nm] and l[7]!='Brim']); W=v@T[:3]+T[3]; gx=np.r_[S[:,0],S[:,2]]; gy=np.r_[S[:,1],S[:,3]]; sh=np.array([(gx.min()+gx.max())/2-(W[:,0].min()+W[:,0].max())/2,(gy.min()+gy.max())/2-(W[:,1].min()+W[:,1].max())/2]); print('gcode shift vs mesh',sh.round(2),'g',round(S[:,5].sum()*1.24e-3,2))
Ri=np.linalg.inv(T[:3]); lay=.2
def back(P3): q=(P3-T[3])@Ri-vc+off; return np.c_[q[:,0],q[:,2],-q[:,1]] if c=='F' else np.c_[q[:,0],-q[:,2],q[:,1]]     # -> airplane x,y,z
n0=np.maximum(1,np.ceil(np.hypot(S[:,2]-S[:,0],S[:,3]-S[:,1])/(h/4)).astype(int)); r=np.repeat(np.arange(len(S)),n0); t=(np.arange(len(r))-np.repeat(np.cumsum(n0)-n0,n0)+.5)/n0[r]; a=S[:,:2]-sh; b=S[:,2:4]-sh; ln=np.maximum(np.hypot(*(b-a).T),1e-6); w=np.clip(S[:,5]/ln/lay,.2,.9); no=np.c_[-(b-a)[:,1],(b-a)[:,0]]/ln[:,None]
lo=d.min(0)-2*h; n=np.ceil((d.max(0)+2*h-lo)/h).astype(int); D=np.zeros(n)
for o in(-.4,-.2,0,.2,.4):
  for dz in(-.05,-.15):
    p3=np.c_[a[r]+(b-a)[r]*t[:,None]+no[r]*(o*w[r])[:,None],S[r,4]+dz]; j=np.floor((back(p3)-lo)/h).astype(int); ok=((j>=0)&(j<n)).all(1); np.add.at(D,tuple(j[ok].T),(S[r,5]/n0[r]/10)[ok])
D/=h**3; _o=((back(np.c_[(a+b)/2,S[:,4]-.1])<d.min(0)-.3)|(back(np.c_[(a+b)/2,S[:,4]-.1])>d.max(0)+.3)).any(1); print('g outside part box',round(S[_o,5].sum()*1.24e-3,3)); print('vol check',round(D.sum()*h**3*1.24e-3,2),'max',D.max().round(2)); D=np.minimum(D,1); D[D<.08]=0
