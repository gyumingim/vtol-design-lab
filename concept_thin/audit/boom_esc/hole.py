"""3D orthotropic solid FE (Q2, 27-node) of tube 25/23 with an oval cut-out.
x along tube, s = angle. O-grid round the hole (super-ellipse map), clamp ring as fixed outer surface, load as rigid section at the motor clamp."""
import sys,json,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sla
Rm=12.;t=1.;R0=11.5
def lag(z): return np.array([z*(z-1)/2,1-z*z,z*(z+1)/2]),np.array([z-.5,-2*z,z+.5])
def mesh(L,xh,a,b,nr=9,na=6,nt=1,shape='oval'):
    """structured quads (9 node) in (x,arc) ; hole centre x=xh, half size a (x) b (arc at Rm)"""
    H=Rm*np.pi/2.4; W=max(1.25*a+3,H*.6); W=min(W,xh-.0,L-xh) if xh>0 else W
    nodes={};N=[];Q=[]
    def nid(x,s):
        s=(s+Rm*np.pi)%(2*Rm*np.pi)-Rm*np.pi
        if abs(s+Rm*np.pi)<1e-6: s=Rm*np.pi
        k=(round(x*2e3),round(s*2e3))
        for d in((0,0),(0,1),(1,0),(0,-1),(-1,0),(1,1),(-1,-1),(1,-1),(-1,1)):
            q=(k[0]+d[0],k[1]+d[1])
            if q in nodes: return nodes[q]
        nodes[k]=len(N);N.append((x,s));return nodes[k]
    # block around the hole: angle param along square edge, radial graded
    xl,xr=XL,XR
    def outer(u):  # u in 0..8 : perimeter of rectangle, start (xr,0) ccw
        u=u%8; c=[(xr,0),(xr,H),(xh,H),(xl,H),(xl,0),(xl,-H),(xh,-H),(xr,-H),(xr,0)]; i=int(u); f=u-i; return np.array(c[i])*(1-f)+np.array(c[i+1])*f
    def inner(u):
        if shape=='slot':   # straight sides, round ends (radius b)
            th=u*np.pi/4; c,s=np.cos(th),np.sin(th); n=6.; 
            # obround: polar radius of a stadium
            l=a-b; 
            if abs(s)*l<=1e-12: r=a
            else:
                r=b/abs(s)
                if r*abs(c)>l: B=l*abs(c); r=B+np.sqrt(max(B*B-l*l+b*b,0))
            return np.array([xh+r*c,r*s])
        # oval: parameter blend so points sit well on ellipse
        th=u*np.pi/4; th=np.arctan2(a**.5*np.sin(th),b**.5*np.cos(th)) if False else th
        return np.array([xh+a*np.cos(th),b*np.sin(th)])
    M=8*na; g=1.45; rr=np.r_[0,np.cumsum(g**np.arange(nr))]; rr/=rr[-1]
    rf=np.zeros(2*nr+1); rf[::2]=rr; rf[1::2]=(rr[1:]+rr[:-1])/2
    G=np.zeros((2*nr+1,2*M),int)
    for j in range(2*M):
        u=j/(2*M)*8; o,i=outer(u),inner(u)
        for r in range(2*nr+1): G[r,j]=nid(*(i*(1-rf[r])+o*rf[r]))
    for r in range(nr):
        for j in range(M): Q.append([G[2*r+p,(2*j+q)%(2*M)] for q in range(3) for p in range(3)])
    # rest: grid lines from the rectangle edges
    def line(p,q,n): return np.linspace(p,q,2*n+1)
    sy=np.r_[line(-H,0,na)[:-1],line(0,H,na)]; full=2*np.pi*Rm; nb=max(6,int((full-2*H)/3.5)); sb=np.linspace(H,full-H,2*nb+1)
    xm=np.r_[line(xl,xh,na)[:-1],line(xh,xr,na)]
    def grid(xs,ss):
        I=np.array([[nid(x,s) for s in ss] for x in xs])
        for i in range(0,len(xs)-1,2):
            for j in range(0,len(ss)-1,2): Q.append([I[i+p,j+q] for q in range(3) for p in range(3)])
    grid(xm,sb); sall=np.r_[sy[:-1],sb]
    def seg(p,q,h): return line(p,q,max(1,int(np.ceil((q-p)/h))))
    for i in range(len(XK)-1):
        p,q=XK[i],XK[i+1]
        if q<=xl+1e-9 or p>=xr-1e-9: grid(seg(p,q,2.5 if min(abs(p-xl),abs(q-xl),abs(p-xr),abs(q-xr))<25 else 6),sall)
    return np.array(N),np.array(Q)
def solve(mat,XF,cases,nt=2,Lload=0.):
    """fixed outer surface x in XF; load section x=0 (rigid). cases: F(3),M(3) at x=0 on tube axis"""
    n2=len(P2);nz=2*nt+1;zz=np.linspace(R0,R0+t,nz)
    E1,E2,E3,n12,n13,n23,G12,G13,G23=mat
    S=np.zeros((6,6));S[0,0]=1/E1;S[1,1]=1/E2;S[2,2]=1/E3;S[0,1]=S[1,0]=-n12/E1;S[0,2]=S[2,0]=-n13/E1;S[1,2]=S[2,1]=-n23/E2;S[3,3]=1/G12;S[4,4]=1/G13;S[5,5]=1/G23
    C=np.linalg.inv(S)   # 1=x 2=theta 3=r ; 12,13,23
    ec=np.hstack([Q2+k*n2 for k in range(0,0)]) if 0 else None
    T=[]
    for l in range(nt): T.append(np.hstack([Q2+(2*l+m)*n2 for m in range(3)]))
    T=np.vstack(T); ne=len(T); lay=np.repeat(np.arange(nt),len(Q2))
    X=np.repeat(P2[None],nz,0).reshape(-1,2); r=np.repeat(zz,n2)
    # unwrap angle per element
    ang=X[:,1][T]/Rm; ang=np.where(ang-ang[:,:1]>np.pi,ang-2*np.pi,np.where(ang-ang[:,:1]<-np.pi,ang+2*np.pi,ang))
    xe=np.stack([X[:,0][T],ang,r[T]],-1)      # param coords (x, theta, r) ; geometry isoparametric in param space, mapped by cylinder exactly
    gp=np.array([-.6**.5,0,.6**.5]);gw=np.array([5,8,5])/9.
    def shp(a,b,c):
        A,dA=lag(a);B,dB=lag(b);Cc,dC=lag(c); f=lambda u,v,w:np.einsum('i,j,k->kji',u,v,w).ravel(); return f(A,B,Cc),np.array([f(dA,B,Cc),f(A,dB,Cc),f(A,B,dC)])
    def BM(a,b,c):
        sh,d=shp(a,b,c); J=np.einsum('in,enk->eik',d,xe); det=np.linalg.det(J); dq=np.linalg.solve(J,np.broadcast_to(d,(ne,3,27))) # d/dx, d/dtheta, d/dr
        th=np.einsum('n,en->e',sh,xe[:,:,1]);rr=np.einsum('n,en->e',sh,xe[:,:,2])
        # cylindrical displacement comps (ux,ut,ur) at nodes ; interpolate them
        B=np.zeros((ne,6,81)); dx,dt,dr=dq[:,0],dq[:,1]/rr[:,None],dq[:,2]; s=sh[None]/rr[:,None]
        B[:,0,0::3]=dx; B[:,1,1::3]=dt; B[:,1,2::3]=s; B[:,2,2::3]=dr
        B[:,3,0::3]=dt; B[:,3,1::3]=dx; B[:,4,0::3]=dr; B[:,4,2::3]=dx; B[:,5,1::3]=dr-s; B[:,5,2::3]=dt
        return B,np.abs(det)*rr,th,rr
    Ke=np.zeros((ne,81,81))
    for i in range(3):
        for j in range(3):
            for k in range(3): B,dV,_,_=BM(gp[i],gp[j],gp[k]); Ke+=np.einsum('eai,ab,ebj,e->eij',B,C,B,dV*gw[i]*gw[j]*gw[k],optimize=True)
    D=(T[:,:,None]*3+np.arange(3)).reshape(ne,81); nd=3*len(X)
    K=sp.csr_matrix((Ke.ravel(),(np.repeat(D,81,1).ravel(),np.tile(D,(1,81)).ravel())),(nd,nd)); del Ke
    th=X[:,1]/Rm; out=abs(r-(R0+t))<1e-9; fix=np.zeros(len(X),bool)
    for a,b in XF: fix|=out&(X[:,0]>=a-1e-6)&(X[:,0]<=b+1e-6)
    mst=abs(X[:,0])<1e-6
    # rigid: cyl comps at node from 6 dof (y=r cos th [outboard], z=r sin th)
    free=~(fix|mst); fd=np.flatnonzero(np.repeat(free,3)); ii=np.flatnonzero(mst); Tm=np.zeros((3*len(ii),6)); y,z=r[ii]*np.cos(th[ii]),r[ii]*np.sin(th[ii]); c_,s_=np.cos(th[ii]),np.sin(th[ii])
    # u = U + w x r, r=(0,y,z)
    ux=np.c_[np.ones(len(ii)),0*y,0*y,0*y,z,-y]; uy=np.c_[0*y,np.ones(len(ii)),0*y,-z,0*y,0*y]; uz=np.c_[0*y,0*y,np.ones(len(ii)),y,0*y,0*y]
    Tm[0::3]=ux; Tm[1::3]=-s_[:,None]*uy+c_[:,None]*uz; Tm[2::3]=c_[:,None]*uy+s_[:,None]*uz
    md=(ii[:,None]*3+np.arange(3)).ravel()
    P=sp.bmat([[sp.csr_matrix((np.ones(len(fd)),(fd,np.arange(len(fd)))),(nd,len(fd))),sp.csr_matrix((Tm.ravel(),(np.repeat(md,6),np.tile(np.arange(6),len(md)))),(nd,6))]]).tocsr()
    A=(P.T@K@P).tocsc(); f=np.zeros((A.shape[0],len(cases)))
    for i,c in enumerate(cases): f[-6:,i]=np.r_[c[1],c[2]]
    lu=sla.splu(A,permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True),diag_pivot_thresh=0.); U=P@lu.solve(f); print('dof',A.shape[0],'tip',U[md[:3]].shape,flush=True)
    res=[]
    for a in(-1,-.5,0,.5,1):   # stress: sample at superconvergent-ish + edge points
        for b in(-1,-.5,0,.5,1):
            for c in(-.99,0,.99):
                B,dV,thg,rr=BM(a,b,c); s=np.einsum('ab,ebi,eic->eac',C,B,U[D],optimize=True); sh,_=shp(a,b,c); xg=np.einsum('n,en->e',sh,xe[:,:,0]); res.append((xg,thg,rr,s,dV))
    return [np.concatenate(q) for q in zip(*res)]
MAT={'UD':(120e3,9e3,9e3,.3,.3,.4,4500,4500,3200),'0/90':(88e3,43e3,9e3,.06,.3,.3,4500,4000,3200),'0/90/45':(70e3,30e3,9e3,.3,.3,.3,12000,4000,3200)}
def build(xh,ring,end,a,b,shape,nr,na):
    global P2,Q2,XK,XL,XR
    H=Rm*np.pi/2.4; w=1.25*a+4
    XL=xh-w; XR=min(xh+w,ring) if ring-(xh+a)>.9 else xh+w
    XK=sorted({0.,XL,XR,ring,min(end,ring+35)}|({ring} if ring>XR+1e-6 else set())); XK=[k for i,k in enumerate(XK) if i==0 or k-XK[i-1]>1e-3]
    P2,Q2=mesh(XK[-1],xh,a,b,nr,na,1,shape); return XK
def cyl(s): return s
S0=50. # section 50 mm outboard of the hole
def load(d,F,T0=(0,0,0),z=51.):   # force at the prop, d = motor to section, extra moment
    r=np.array([-d,0,z]); F=np.array(F,float); return np.cross(r,F)+np.array(T0,float)
def cases(site):
    d=(115 if site=='front' else 125)-S0; q=50/2**.5; o=[('side +50',(0,50,0)),('side -50',(0,-50,0)),('up 50',(0,0,50)),('diag ++',(0,q,q)),('diag +-',(0,q,-q))]
    c=[(n,F,load(d,F)) for n,F in o]
    c+=[('thrust 45.5+yaw .95',(0,0,45.5),load(d,(0,0,45.5),(0,0,950)))]
    return c
def report(site,mat,a,b,shape,ring=None,nr=9,na=6,extra=None,nt=2,verbose=1):
    xh=S0; rg=S0+(37 if site=='front' else 10) if ring is None else S0+ring; en=S0+(78.25 if site=='front' else 51.25)
    XK=build(xh,rg,en,a,b,shape,nr,na); cs=cases(site)+(extra or [])
    xg,th,rr,s,dV=solve(MAT[mat],[(rg,XK[-1])],cs,nt)
    thw=(th+np.pi)%(2*np.pi)-np.pi; ax=xg-xh; ay=thw*Rm
    # distance from hole edge
    if shape=='slot': l=a-b; dist=np.hypot(np.maximum(abs(ax)-l,0),ay)-b
    else: 
        q=np.hypot(ax/a,ay/b); dist=(q-1)*np.hypot(ax,ay)/np.maximum(q,1e-9)
    near=(dist<9)&(xg<=rg+a)&(xg>4)
    ring_=(xg<rg-.0)&(xg>rg-8)&(dist>1)
    print(f'== {site} {mat} {shape} {2*a}x{2*b} ring gap {rg-xh-a:.1f} els {len(Q2)*nt}',flush=True); out=[]
    for i,c in enumerate(cs):
        v=s[...,i] if s.ndim==3 else s; sx,sh,sr,t12=v[:,0],v[:,1],v[:,2],v[:,3]; p=near; p1=near&(dist>=1.); 
        Mz=c[2]+np.cross((-xh,0,0),c[1]); nom=np.hypot(Mz[1],Mz[2])*12.5/(np.pi/64*(25**4-23**4)); tn=abs(Mz[0])*12.5/(np.pi/32*(25**4-23**4))
        h=np.hypot(sx/200,t12/60); k=np.argmax(np.where(p,h,0))
        r=dict(c=c[0],nom=round(nom,1),tau_nom=round(tn,1),sx=round(abs(sx[p]).max(),1),sx1=round(abs(sx[p1]).max(),1),t=round(abs(t12[p]).max(),1),t1=round(abs(t12[p1]).max(),1),hoop=round(sh[p].max(),1),hoopc=round(sh[p].min(),1),hoop1=round(sh[p1].max(),1),SF=round(1/h[p].max(),2),SF1=round(1/h[p1].max(),2),at=(round(float(ax[k]),1),round(float(ay[k]),1)),ringSF=round(1/h[ring_].max(),2)); out.append(r); print('  ',' '.join(f'{k}={v if isinstance(v,(str,tuple)) else float(v)}' for k,v in r.items()),flush=True)
    return out
if __name__=='__main__':
    j=sys.argv[1]
    if j=='test':
        report('front','UD',4.5,4.5,'oval',na=4,nr=7); report('front','UD',.6,.6,'oval',na=4,nr=9)
    ex=[('land7.2+twist',(0,9,90),(600,6300,-950))]
    if j=='main':
        k=dict(nt=1,na=5,nr=9,extra=ex)
        for m in('0/90','UD','0/90/45'):
            for st in('front','rear'): report(st,m,8,3,'slot',**k)
        report('rear','0/90',8,3,'oval',**k); report('rear','0/90',8,3.5,'slot',**k)
        report('rear','UD',8,4,'slot',**k)
        report('rear','0/90',4.5,4.5,'oval',**k); report('rear','UD',4.5,4.5,'oval',**k)
        report('rear','0/90',8,3,'slot',ring=25,**k); report('rear','UD',8,3,'slot',ring=25,**k)
        report('rear','UD',8,3,'slot',nt=2,na=5,nr=11,extra=ex)
