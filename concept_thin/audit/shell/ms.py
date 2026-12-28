# independent shell check: quads, MITC4 plate + QM6 membrane, thickness from CAD sections (not skin_fe.py). args: h [x0]
import sys,json,time,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from manifold3d import Manifold,Mesh64
from shapely.geometry import Polygon,LineString
from shapely.ops import unary_union
import shapely
R='C:/Users/a3162/vtol_cad/audit_body/sh/body/'
E,nu=2700.,.35; YP=31.5
SC=json.load(open(R+'params.json',encoding='utf8'))['body']['cover_screws']
def ld(n): d=np.load(('' if n=='OUT' else R+'out/')+n+'.npz'); return Manifold(Mesh64(d['v'].astype(float),d['f'].astype(np.uint64))).transform([[0,1,0,0],[0,0,1,0],[1,0,0,0]])
def sec(m,x):
    p=[np.array(q) for q in m.slice(float(x)).to_polygons() if len(q)>2]; o=[Polygon(q).buffer(0) for q in p if np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1])>0]; i=[Polygon(q).buffer(0) for q in p if np.sum(q[:,0]*np.roll(q[:,1],-1)-np.roll(q[:,0],-1)*q[:,1])<=0]
    return unary_union(o).difference(unary_union(i)) if o else Polygon()
def ray(b,p,n,deep=False):   # first material from outside. n outward (2D)
    a=p+1.2*n; L=LineString([a,p-14*n]); q=b.intersection(L)
    s=[np.sort([np.dot(a-np.array(c),n) for c in (g.coords[0],g.coords[-1])]) for g in getattr(q,'geoms',[q]) if g.geom_type=='LineString' and g.length>.05]
    if not s: return 0.,0.
    s=sorted(s,key=lambda v:v[0]); m=[s[0][0],s[0][1]]
    for v in s[1:]:
        if v[0]-m[1]<.02: m[1]=v[1]
    return (m[1]-m[0],m[0]-1.2) if m[0]-1.2<(14 if deep else 1.6) else (0.,0.)
def mesh(h,x0=-37.2,x1=387.,parts=('B1','B2')):
    ms={n:ld(n) for n in(*parts,'OUT')}; xs=np.arange(x0,x1,h); out=[]; na=None; prof=[]
    fx=np.sort(np.r_[xs,xs[:-1]+h/2]); S=[]
    for x in fx:
        b=unary_union([sec(ms[k],x) for k in parts]); e=sec(ms['OUT'],x); e=max(getattr(e,'geoms',[e]),key=lambda g:g.area); S.append((b,np.array(Polygon(e.exterior).simplify(.02).exterior.coords)))
    L=max(LineString(s[1]).length for s in S); na=int(np.ceil(L/h/2))*2
    P=np.zeros((len(fx),2*na,2)); N=np.zeros_like(P)
    for i,(b,c) in enumerate(S):
        if np.sum(c[:-1,0]*c[1:,1]-c[1:,0]*c[:-1,1])<0: c=c[::-1]
        l=LineString(c); it=l.intersection(LineString([(0,-50),(0,200)])); pt=[p for g in getattr(it,'geoms',[it]) for p in g.coords]; T=l.length
        top=l.project(shapely.geometry.Point(max(pt,key=lambda p:p[1]))); bot=l.project(shapely.geometry.Point(min(pt,key=lambda p:p[1])))
        d1=(bot-top)%T; s=np.r_[top+d1*np.arange(na)/na,bot+(T-d1)*np.arange(na)/na]%T; q=lambda s: np.array([l.interpolate(v%T).coords[0] for v in s]); P[i]=q(s); t=q(s+.4)-q(s-.4); t/=np.linalg.norm(t,axis=1)[:,None]; N[i]=np.c_[t[:,1],-t[:,0]]
    t=np.zeros(P.shape[:2]); D=t.copy(); sl_=np.gradient(P,fx,axis=0); cs=1/np.sqrt(1+(sl_*N).sum(2)**2)
    for i,(b,c) in enumerate(S):
        shapely.prepare(b)
        for j in range(2*na): t[i,j],D[i,j]=ray(b,P[i,j],N[i,j],False)
    t=t*cs
    # nodes: every 2nd station and every 2nd arc point ; element centre at odd odd
    Pn,Nn,tn,Dn=P[::2,::2],N[::2,::2],t[::2,::2],D[::2,::2]; nx,n2=tn.shape; V=np.concatenate([np.broadcast_to(fx[::2][:,None,None],(nx,n2,1)),Pn-Nn*(Dn+tn/2)[...,None]],2); Q=[];th=[];tc=[]
    for i in range(nx-1):
        for j in range(n2):
            k=[(i,j),(i+1,j),(i+1,(j+1)%n2),(i,(j+1)%n2)]; a=[tn[q] for q in k]; c=[t[2*i+1,2*j+1],t[2*i,2*j+1],t[2*i+2,2*j+1],t[2*i+1,2*j],t[2*i+1,(2*j+2)%(2*n2)]]
            if min(a)>.3 and min(c)>.3: Q.append([q[0]*n2+q[1] for q in k]); th.append(min(*a,*c)); tc.append(np.mean(a+c))
    Q=np.array(Q); th=np.array(th); tc=np.array(tc); from scipy.sparse.csgraph import connected_components as cc
    ed=np.sort(np.stack([Q,np.roll(Q,-1,1)],2).reshape(-1,2),1); key=ed[:,0]*10**7+ed[:,1]; _,ki=np.unique(key,return_inverse=True); A=sp.csr_matrix((np.ones(len(ki)),(np.repeat(np.arange(len(Q)),4),ki))); l=cc(A@A.T,False)[1]; k=l==np.bincount(l).argmax(); print('dropped',(~k).sum(),'of',len(Q)); Q,th,tc=Q[k],th[k],tc[k]
    u,inv=np.unique(Q,return_inverse=True); return V.reshape(-1,3)[u],inv.reshape(-1,4),th,tc,np.c_[np.zeros(len(u)),Nn.reshape(-1,2)[u]]
G=1/np.sqrt(3); XI=np.array([-1,1,1,-1.]); ET=np.array([-1,-1,1,1.])
class Sh:
    def __init__(s,V,Q,th):
        s.V,s.Q,s.th=V,Q,th; q=V[Q]; ez=np.cross(q[:,2]-q[:,0],q[:,3]-q[:,1]); s.A=np.linalg.norm(ez,axis=1)/2; ez/=np.linalg.norm(ez,axis=1)[:,None]; ex=np.array([1.,0,0])-ez[:,:1]*ez; ex/=np.linalg.norm(ex,axis=1)[:,None]; ey=np.cross(ez,ex); s.R=np.stack([ex,ey,ez],1); s.n=ez
        X=np.einsum('eij,ekj->eki',s.R,q-q.mean(1,keepdims=True))[:,:,:2]; s.X=X; n=len(Q); D=E/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); s.D=D; Gs=E/2/(1+nu)*5/6
        def dN(x,e): return np.array([XI*(1+ET*e)/4,ET*(1+XI*x)/4])
        def jac(x,e): J=np.einsum('ak,ekb->eab',dN(x,e),X); return J,np.linalg.det(J),np.linalg.inv(J)
        J0,d0,i0=jac(0,0); s.d0=d0; Km=np.zeros((n,12,12)); Kp=np.zeros((n,12,12))
        def Bm(x,e):
            J,d,i=jac(x,e); g=np.einsum('eab,bk->eak',i,dN(x,e)); B=np.zeros((n,3,12)); B[:,0,0:8:2]=g[:,0];B[:,1,1:8:2]=g[:,1];B[:,2,0:8:2]=g[:,1];B[:,2,1:8:2]=g[:,0]
            gi=np.einsum('eab,bk->eak',i0,np.array([[-2*x,0],[0,-2*e]]))*(d0/d)[:,None,None]
            for m in(0,1): B[:,0,8+2*m]=gi[:,0,m];B[:,1,9+2*m]=gi[:,1,m];B[:,2,8+2*m]=gi[:,1,m];B[:,2,9+2*m]=gi[:,0,m]
            return B,d
        def Bb(x,e):   # dof w,tx,ty ; bx=ty, by=-tx
            J,d,i=jac(x,e); g=np.einsum('eab,bk->eak',i,dN(x,e)); B=np.zeros((n,3,12)); B[:,0,2::3]=g[:,0];B[:,1,1::3]=-g[:,1];B[:,2,2::3]=g[:,1];B[:,2,1::3]=-g[:,0]; return B,d,i
        def gn(x,e,a):   # covariant shear
            d=dN(x,e)[a]; N=(1+XI*x)*(1+ET*e)/4; J=np.einsum('k,ekb->eb',d,X); B=np.zeros((n,12)); B[:,0::3]=d; B[:,2::3]=N*J[:,:1]; B[:,1::3]=-N*J[:,1:]; return B
        A_,C_,B_,D_=gn(0,1,0),gn(0,-1,0),gn(-1,0,1),gn(1,0,1)
        for x in(-G,G):
            for e in(-G,G):
                B,d=Bm(x,e); Km+=np.einsum('eai,ab,ebj,e->eij',B,D,B,d*th); B,d,i=Bb(x,e); Kp+=np.einsum('eai,ab,ebj,e->eij',B,D,B,d*th**3/12)
                g=np.stack([(1+e)/2*A_+(1-e)/2*C_,(1-x)/2*B_+(1+x)/2*D_],1); g=np.einsum('eab,ebj->eaj',i,g); Kp+=np.einsum('eai,eaj,e->eij',g,g,d*th*Gs)
        Km=Km[:,:8,:8]-np.einsum('eia,eaj->eij',Km[:,:8,8:],np.linalg.solve(Km[:,8:,8:],Km[:,8:,:8])); K=np.zeros((n,24,24)); im=np.array([6*k+a for k in range(4) for a in(0,1)]); ib=np.array([6*k+a for k in range(4) for a in(2,3,4)]); K[np.ix_(np.arange(n),im,im)]+=Km; K[np.ix_(np.arange(n),ib,ib)]+=Kp
        for k in range(4): K[:,6*k+5,6*k+5]+=E*th*s.A*1e-4
        s.T=np.zeros((n,24,24)); 
        for k in range(8): s.T[:,3*k:3*k+3,3*k:3*k+3]=s.R
        K=np.einsum('eai,eab,ebj->eij',s.T,K,s.T); s.ed=(6*Q[:,:,None]+np.arange(6)).reshape(n,24); s.asm=lambda K: sp.csc_matrix((K.ravel(),(np.repeat(s.ed,24,1).ravel(),np.tile(s.ed,(1,24)).ravel())),(6*len(V),)*2); s.K=s.asm(K); s.im,s.ib=im,ib; s.Bm0=Bm(0,0)[0][:,:,:8]; s.Bb0=Bb(0,0)[0]; s.jac=jac; s.dN=dN; s.n_=n
    def fac(s,fix): s.lu=None; kd=np.zeros(6*len(s.V)); kd[fix]=1e5; s.lu=sl.splu(s.K+sp.diags(kd).tocsc(),permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True),diag_pivot_thresh=0.01); s.kd=kd
    def st(s,U):
        u=np.einsum('eij,ej->ei',s.T,U[s.ed]); m=np.einsum('ab,ebj,ej->ea',s.D,s.Bm0,u[:,s.im]); b=np.einsum('ab,ebj,ej->ea',s.D,s.Bb0,u[:,s.ib])*s.th[:,None]/2; s.mem=m; f=np.stack([m+b,m-b],1); return f
    def buck(s,U):
        s.st(U); N=s.mem*s.th[:,None]; kg=np.zeros((s.n_,24,24))
        for x in(-G,G):
            for e in(-G,G):
                J,d,i=s.jac(x,e); g=np.einsum('eab,bk->eak',i,s.dN(x,e)); S=np.stack([np.stack([N[:,0],N[:,2]],1),np.stack([N[:,2],N[:,1]],1)],1); k=np.einsum('eak,eab,ebl,e->ekl',g,S,g,d)
                for a in range(3): kg[:,a::6,a::6]+=k
        Kg=s.asm(kg); K=s.K+sp.diags(s.kd).tocsc(); op=sl.LinearOperator(K.shape,matvec=s.lu.solve,dtype=float); w=sl.eigsh(-Kg,k=4,M=K,Minv=op,which='LA',return_eigenvectors=True); w,m=w; o=np.argsort(w)[::-1]; return (1/w[o]).round(2),m[:,o]
pr=lambda f:((f[...,0]+f[...,1])/2+np.hypot((f[...,0]-f[...,1])/2,f[...,2])).max(1)
