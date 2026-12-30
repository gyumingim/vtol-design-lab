"""rear bay: side plate + doublers glued to C45, half model. Loads of the aluminium parts put on the plate stack. python rear4.py h case(272|344|both) sym|anti [F scale]"""
exec(open(__file__.replace('rear6.py','gen.py'),encoding='utf8').read().split("def rast")[0])
import sys,keel,scipy.sparse as sp,scipy.sparse.linalg as sl
from shapely.geometry import Polygon; from shapely import contains_xy
h=eval(sys.argv[1]); case=sys.argv[2]; sym=sys.argv[3]; nog=len(sys.argv)>4 and sys.argv[4]=='nog'
C45=load('ref_C45'); XC=296.; WA,WB=230.,262.; xs=np.r_[np.arange(222,WA-.01,2.),np.arange(WA,WB-.01,h),np.arange(WB,344.01,2.)] if h<1 else np.arange(222,344.01,h); zs=np.arange(56,96.01,h); ys=np.array([0,3,6,9,12,15,18,21,24,26,27,28,28.2,29.2,30.2,30.5,31.5,32.5,32.8,34.05,35.3])
cx,cz=(xs[1:]+xs[:-1])/2,(zs[1:]+zs[:-1])/2; X,Z=np.meshgrid(cx,cz,indexing='ij'); T=np.array([[1,0,0,0],[0,0,1,0],[0,-1,0,0]],float)
def ins(cs):
    r=np.zeros(X.shape,int)
    for q in cs.to_polygons(): a=np.array(q); ar=np.sum(a[:,0]*np.roll(a[:,1],-1)-np.roll(a[:,0],-1)*a[:,1]); r+=contains_xy(Polygon(q).buffer(0),X,Z)*(1 if ar>0 else -1)
    return r>0
sh=keel.shapes(); pl={k:ins(sh[k][0]-union2([keel.circ(q) for q in sh[k][1]]) if 0 else sh[k][0]) for k in ('옆판_2.0','덧판_안_2.0','덧판_뒤밖_2.5')}
hole=np.zeros(X.shape,bool)
for q in sh['옆판_2.0'][1]:
    if q['d']>7: hole|=np.hypot(X-q['x'],Z-q['z'])<q['d']/2
M=np.zeros((len(cx),len(ys)-1,len(cz)),int); ym=(ys[1:]+ys[:-1])/2
Tm=np.array([[1,0,0,0],[0,0,1,0],[0,-1,0,0]],float); C_=C45.transform(Tm)      # new z = -y
for j,y in enumerate(ym):
    if y<28: c=C_.slice(-y); m=np.zeros(X.shape,int); 
    if y<28:
        for q in c.to_polygons(): a=np.array(q); ar=np.sum(a[:,0]*np.roll(a[:,1],-1)-np.roll(a[:,0],-1)*a[:,1]); m+=contains_xy(Polygon(q).buffer(0),X,Z)*(1 if ar>0 else -1)
        M[:,j]=np.where(m>0,1,0); r=np.hypot(y,Z-np.vectorize(lambda v:float(G.tube_z(v)))(X)); M[:,j][(r<15)&(r>11)]=5; M[:,j][(np.hypot(X-286,Z-73)<7)&(np.hypot(X-286,Z-73)>4)]=5
    else:
        a,b,c=pl['덧판_안_2.0'],pl['옆판_2.0'],pl['덧판_뒤밖_2.5']; k=[(28.2,3,None),(30.2,2,a),(30.5,3,None),(32.5,2,b),(32.8,3,None),(35.3,2,c)]
        i=next(i for i,(t,_,_) in enumerate(k) if y<t); mm=k[i][1]; s=k[i][2] if mm==2 else {0:a,2:a&b,4:b&c}[i]
        if i==0: s=a&(M[:,j-1]>0) if not nog else a&(M[:,j-1]>0)&(Z<66)
        M[:,j]=np.where(s&~hole,mm,0)
        rr=np.hypot(X-286,Z-73); M[:,j][(rr<7.2)&(rr>4)]=5
XG=float(sys.argv[6]) if len(sys.argv)>6 else 999.
for px_,pz_ in ((310.,73.73),(236.,76.48)):      # C45 cross pins: touch plates and tail tube, free of the C45 plastic
    r=np.hypot(X-px_,Z-pz_)
    for j,y in enumerate(ym):
        m=M[:,j]; t_=np.hypot(y,Z-73.) ; m[(r<5)&(m==1)]=0; m[(r<4)&((y<31) if px_<300 and False else (y<35.3 if px_>300 else y<32.5))]=6; M[:,j]=m
for j,y in enumerate(ym):
    if y<28: m=M[:,j]; rr=np.hypot(X-286,Z-73); m[(rr<8.2)&(rr>=6.9)&(m==1)]=0; M[:,j]=m      # root pin free of C45
if XG<900:
    g=np.flatnonzero(np.abs(ym-28.1)<.05)[0]; m=M[:,g]; m[(X>XG)&(m==3)]=0; M[:,g]=m
    for sx,sz in ((300.,73.),(320.,71.6)):
        r=np.hypot(X-sx,Z-sz)<1.6
        for j,y in enumerate(ym):
            if y>19: m=M[:,j]; m[r]=4; M[:,j]=m
nu=.3; Em=np.array([0,2700.,54000.,3000.,200000.,60000.,110000.]); gp=np.array([-1,1])/np.sqrt(3); cn=np.array([[a,b,c] for a in (0,1) for b in (0,1) for c in (0,1)]); sg=2*cn-1; mu=1/(2*(1+nu)); D=np.zeros((6,6)); D[:3,:3]=nu/((1+nu)*(1-2*nu)); D[range(3),range(3)]+=2*mu; D[range(3,6),range(3,6)]=mu
def Bm(p,L):
    B=np.zeros((6,24))
    for a in range(8):
        s=sg[a]; q=1+s*p; X_,Y_,Z_=np.array([s[0]*q[1]*q[2],s[1]*q[0]*q[2],s[2]*q[0]*q[1]])/8*2/L; B[:,3*a:3*a+3]=[[X_,0,0],[0,Y_,0],[0,0,Z_],[Y_,X_,0],[0,Z_,Y_],[Z_,0,X_]]
    return B
nn=(len(xs),len(ys),len(zs)); nid=lambda i,j,k:(i*nn[1]+j)*nn[2]+k; el=np.argwhere(M>0); mt=M[tuple(el.T)]; ed=np.stack([3*nid(el[:,0]+a,el[:,1]+b,el[:,2]+c)+d for a,b,c in cn for d in range(3)],1); N=3*np.prod(nn); K=sp.csr_matrix((N,N)); dy=np.diff(ys)
for j in range(len(dy)):
  for hx in np.unique(np.round(np.diff(xs),6)):
    e=(el[:,1]==j)&(np.abs(np.diff(xs)[el[:,0]]-hx)<1e-4); L=np.array([hx,dy[j],h]); Ke=sum(Bm(np.array([a,b,c]),L).T@D@Bm(np.array([a,b,c]),L) for a in gp for b in gp for c in gp)*np.prod(L)/8; E_=ed[e]; K=K+sp.coo_matrix(((Ke.ravel()[None]*Em[mt[e]][:,None]).ravel(),(np.repeat(E_,24,1).ravel(),np.tile(E_,(1,24)).ravel())),(N,N)).tocsr()
gx,gy,gz=[a.ravel() for a in np.meshgrid(xs,ys,zs,indexing='ij')]; on=np.zeros(N//3,bool); on[np.unique(ed[:,::3]//3)]=True; F=np.zeros(N)
def put(x,z,r,y,f):
    k=np.flatnonzero(on&(np.hypot(gx-x,gz-z)<=r)&(np.abs(gy-y)<.01)); assert len(k),(x,z,y)
    for d in range(3): F[3*k+d]+=f[d]/len(k)
s=.5 if sym[-1]=='1' else 1.
L272=[(272,78.5,2.8,28.2,(0,331,-510)),(272,65.5,3.,32.5,(0,-331,0))]; L344=[(327,71,3.5,28.2,(177,560,192)),(338,71,3.5,32.8,(9,187,-701)),(328.9,67.5,3.,35.3,(0,-747,0))]
TW=float(sys.argv[5]) if len(sys.argv)>5 else 0.      # N mm of twist left over (plate mid y 31.75), as a couple stud head / foot edge
def foot(x,z,Fz,ro,yo): put(x,z,ro,28.2,(0,TW/10,-Fz/2)); put(x,z,ro,yo,(0,0,-Fz/2)); put(x,z-5.5 if x<300 else z-4.5,2.,yo,(0,-TW/10,0))
for t in case.split('+'):
    x,z,Fz=[float(v) for v in t.split(',')]; foot(x,z,Fz,2.9,35.3 if x>276 else 32.5)
fx=np.zeros(N,bool); mid=gy<.01
if sym=='sym': fx[1::3]|=mid
else: fx[0::3]|=mid; fx[2::3]|=mid
e=(gx<222.01)&on; fx[0::3]|=e; fx[2::3]|=e; fx[1::3]|=e&(sym!='sym')
fr=np.flatnonzero(np.repeat(on,3)&~fx); A=K[fr][:,fr]
from pypardiso import PyPardisoSolver
At=sp.triu(A).tocsr(); At.sort_indices(); so=PyPardisoSolver(mtype=2,size_limit_storage=0); u=np.zeros(N); u[fr]=np.ravel(so.solve(At,F[fr]))
print(sys.argv[1:],'el',len(el),'res',round(float(np.linalg.norm(A@u[fr]-F[fr])/np.linalg.norm(F)),6))
S_=np.zeros((len(el),6))
for j in range(len(dy)):
  for hx in np.unique(np.round(np.diff(xs),6)): e=(el[:,1]==j)&(np.abs(np.diff(xs)[el[:,0]]-hx)<1e-4); S_[e]=(u[ed[e]]@(D@Bm(np.zeros(3),np.array([hx,dy[j],h]))).T)*Em[mt[e]][:,None]
from scipy.ndimage import uniform_filter as uf
def avg(v,e,w=2.): g=np.zeros(X.shape); c=np.zeros(X.shape); g[el[e,0],el[e,2]]=v[e]; c[el[e,0],el[e,2]]=1; n=max(1,int(round(w/h))); return uf(g,n)/np.maximum(uf(c,n),1e-9)*(c>0)*(((cx>WA+1)&(cx<WB-1)) if h<1 else np.ones(len(cx),bool))[:,None]
for nm,y in (('glue C45-doubler',28.1),('glue doubler-plate',30.35),('glue plate-outer',32.65)):
    e=(np.abs(ym[el[:,1]]-y)<.1)&(mt==3); t=avg(S_[:,1],e); q=np.hypot(avg(S_[:,3],e),avg(S_[:,4],e)); i=np.unravel_index(t.argmax(),t.shape); k=np.unravel_index(q.argmax(),q.shape); t5=avg(S_[:,1],e,5.); q5=np.hypot(avg(S_[:,3],e,5.),avg(S_[:,4],e,5.)); cb=np.hypot(np.maximum(t5,0),q5); print('   5x5 mm avg: pull',round(t5.max(),2),'shear',round(q5.max(),2),'both',round(cb.max(),2)); print(nm,'pull 2mm avg',round(t.max(),2),(cx[i[0]],cz[i[1]]),'shear',round(q.max(),2),(cx[k[0]],cz[k[1]]))
for nm,m in (('carbon plates',2),('C45 PLA',1)):
    e=mt==m; t=S_; vm=np.sqrt(((t[:,0]-t[:,1])**2+(t[:,1]-t[:,2])**2+(t[:,2]-t[:,0])**2)/2+3*(t[:,3:]**2).sum(1)); vm[~e]=0; i=vm.argmax(); pr=np.linalg.eigvalsh(S_[e][:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3))[:,2]; print(nm,'vM',round(float(vm[i])if m==2 else float(vm[i]),1),(cx[el[i,0]],ym[el[i,1]],cz[el[i,2]]),'max pull',round(float(pr.max()),1),'xz shear',round(float(np.abs(S_[e][:,5]).max()),1))
print('plate move mm',round(float(np.abs(u.reshape(-1,3)[on][:,1]).max()),3))

for px_,pz_ in ((310.,73.73),(236.,76.48)):
    for yy in (20.,25.,28.1):
        jj=np.argmin(abs(ym-yy)); e=(mt==6)&(el[:,1]==jj)&(np.hypot(cx[el[:,0]]-px_,cz[el[:,2]]-pz_)<4.5); print('pin',px_,'y',ym[jj],'shear x,z',round(float(S_[e,3].sum()*h*h)),round(float(S_[e,4].sum()*h*h)),'bending Nm about x',round(float((S_[e,1]*(cz[el[e,2]]-pz_)).sum()*h*h/1e3),2),'peak',round(float(abs(S_[e,1]).max())))
if XG<900:
    for sx,sz in ((300.,73.),(320.,71.6)):
        e=(mt==4)&(np.abs(ym[el[:,1]]-28.1)<.05)&(np.hypot(cx[el[:,0]]-sx,cz[el[:,2]]-sz)<2); print('screw',sx,'shear x,z N',round(float(S_[e,3].sum()*h*h)),round(float(S_[e,4].sum()*h*h)),'pull',round(float(S_[e,1].sum()*h*h)))
        e=(mt==1)&(np.hypot(cx[el[:,0]]-sx,cz[el[:,2]]-sz)<6); pr=np.linalg.eigvalsh(S_[e][:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3))[:,2]; print('   C45 plastic round it, one cell pull',round(float(pr.max()),1))

        G_=np.zeros((len(cx),len(ys)-1,len(cz),7)); k=(mt==1)&(np.hypot(cx[el[:,0]]-sx,cz[el[:,2]]-sz)<9); G_[tuple(el[k].T)]=np.c_[np.ones(k.sum()),S_[k]]; n_=int(round(2/h)); best=(0,)
        for y0 in range(len(dy)):
            for y1 in range(y0+1,len(dy)+1):
                if ys[y1]>28.01 or not 1.99<=ys[y1]-ys[y0]<=3.01: continue
                W=dy[y0:y1]/dy[y0:y1].sum(); a=(G_[:,y0:y1]*W[None,:,None,None]).sum(1); v=np.stack([uf(a[...,q],n_) for q in range(7)],-1); ok=v[...,0]>.99; t=v[ok][:,1:]
                if len(t): p=np.linalg.eigvalsh(t[:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3))[:,2]; i=int(p.argmax()); best=max(best,(round(float(p[i]),2),float(ys[y0]),float(ys[y1]),np.argwhere(ok)[i].tolist()))
        print('   C45 plastic round it, 2 mm average pull',best)
