"""carbon side plate alone, thin-plate (MITC-free: Morley triangle) check of the twist from the front saddle bolts. python platefe.py mesh_mm full|nowin supports"""
import sys,json,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from shapely.geometry import Polygon,Point
K=json.load(open(sys.argv[1],encoding='utf8'))['keel']; h=float(sys.argv[2]); win=sys.argv[3]=='win'; Mb=float(sys.argv[4]); t=2.; DB=json.loads(sys.argv[5]) if len(sys.argv)>5 else []; WN=json.loads(sys.argv[6]) if len(sys.argv)>6 else None; E=54000.; nu=.3
P=Polygon(K['outline']).buffer(0)
if win:
    for w in (K['windows'] if WN is None else [dict(x=w[:2],z=w[2:]) for w in WN]+K['windows'][:1]): P=P.difference(Polygon([(w['x'][0],w['z'][0]),(w['x'][1],w['z'][0]),(w['x'][1],w['z'][1]),(w['x'][0],w['z'][1])]))
from matplotlib.path import Path
xs=np.arange(-38,200.01,h); zs=np.arange(47.9,98.01,h)
# ACM (non-conforming) rectangular plate element, 12 dof, on grid cells whose centre is inside
cx=(xs[:-1]+xs[1:])/2; cz=(zs[:-1]+zs[1:])/2; from shapely import contains_xy
A=contains_xy(P,*np.meshgrid(cx,cz,indexing='ij')); nx,nz=len(xs),len(zs); nid=lambda i,j:i*nz+j
mon=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3),(3,1),(1,3)]
f=lambda x,y,a,b:np.array([ (np.prod([p-k for k in range(a)])*x**(p-a) if p>=a else 0)*(np.prod([q-k for k in range(b)])*y**(q-b) if q>=b else 0) for p,q in mon],float)
c=[(-h/2,-h/2),(h/2,-h/2),(h/2,h/2),(-h/2,h/2)]; C=np.array([r for x,y in c for r in (f(x,y,0,0),f(x,y,1,0),f(x,y,0,1))]); Ci=np.linalg.inv(C)
D=E*t**3/12/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); B=lambda x,y:np.array([-f(x,y,2,0),-f(x,y,0,2),-2*f(x,y,1,1)])@Ci
g=np.array([-.7745966692,0,.7745966692])*h/2; w=np.array([5,8,5])/9*h/2; Ke=sum(wa*wb*B(a,b).T@D@B(a,b) for a,wa in zip(g,w) for b,wb in zip(g,w))
el=np.argwhere(A); N=np.stack([nid(el[:,0],el[:,1]),nid(el[:,0]+1,el[:,1]),nid(el[:,0]+1,el[:,1]+1),nid(el[:,0],el[:,1]+1)],1); ed=(3*N[:,:,None]+np.arange(3)).reshape(-1,12)
TT=np.full(len(el),t)
for a_,b_,c_,d_,t_ in DB: TT[(cx[el[:,0]]>a_)&(cx[el[:,0]]<b_)&(cz[el[:,1]]>c_)&(cz[el[:,1]]<d_)]=t_
KK=sp.coo_matrix(((Ke.ravel()[None]*(TT/t)[:,None]**3).ravel(),(np.repeat(ed,12,1).ravel(),np.tile(ed,(1,12)).ravel())),(3*nx*nz,)*2).tocsr(); F=np.zeros(3*nx*nz); used=np.unique(ed)
gx,gz=[a.ravel() for a in np.meshgrid(xs,zs,indexing='ij')]; on=np.zeros(nx*nz,bool); on[np.unique(N)]=True
def patch(x0,z0,r): return np.flatnonzero(on&(np.hypot(gx-x0,gz-z0)<=r))
low={34:47.9,106:50.3}
for x,z in ((34,54.),(106,56.3)):      # couple: screw pull at the hole, block foot pushing near the plate's lower edge
    a=patch(x,z,2.75); b=np.flatnonzero(on&(np.abs(gx-x)<=6)&(gz<low[x]+2)); arm=gz[a].mean()-gz[b].mean(); F[3*a]+=Mb/arm/len(a); F[3*b]-=Mb/arm/len(b)
fix=np.flatnonzero(on&(gx>=150)); fd=set((3*fix[:,None]+np.arange(3)).ravel())      # held where the front doubler and C45 region start
nose=np.concatenate([patch(x,z,2.75) for x in (-32,-10) for z in (57,77)]); fd|=set((3*nose[:,None]+np.arange(3)).ravel())      # nose mount taken as rigid (favourable)
fr=np.setdiff1d(used,list(fd)); u=np.zeros(3*nx*nz); u[fr]=sl.spsolve(KK[fr][:,fr].tocsc(),F[fr])
m=(D@B(0,0)@u[ed].T).T; s=m*((TT/t)**3)[:,None]*6/TT[:,None]**2; vm=np.sqrt(s[:,0]**2-s[:,0]*s[:,1]+s[:,1]**2+3*s[:,2]**2); X=cx[el[:,0]]; Z=cz[el[:,1]]
far=~((np.hypot(X-34,Z-54)<7)|(np.hypot(X-106,Z-56.3)<7)|(np.hypot(X+21,Z-67)<18)|(X>145))
for nm,k in (('all',np.ones(len(X),bool)),('away from the holes',far)):
    i=np.flatnonzero(k)[vm[k].argmax()]; j=np.flatnonzero(k)[np.abs(s[k,2]).argmax()]; print(sys.argv[2:4],nm,'vM',round(vm[i]),[round(float(X[i])),round(float(Z[i]),1)],'twist shear',round(abs(s[j,2])),[round(float(X[j])),round(float(Z[j]),1)])
r0=[np.degrees(np.ptp(u[3*patch(x,z,2.75)+2])) for x,z in ((34,54.),(106,56.3))]; print('rotation at bolts deg',[round(float(np.degrees(np.abs(u[3*patch(x,z,2.75)+2]).mean())),2) for x,z in ((34,54.),(106,56.3))])

print('extra g per side',round(float(sum(TT-2)*h*h*1.55e-3),1), 'plate area g',round(len(el)*h*h*2*1.55e-3,1))
