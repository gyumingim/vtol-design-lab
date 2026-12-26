"""뒤 블록 B8R 의 핀 자리 3차원 풀이 (참고용, 부품은 안 바꿈). 하중 418 N 을 고르게 / 바깥으로 1.5배 기울게 / 바깥 5 mm 에만 / 바깥 끝이 평균의 r 배인 세모꼴로, 위와 아래. bash ../lap.sh body pin_fe.py 칸크기 [볼 것 ...]"""
import sys,os,time; sys.path.insert(0,os.getcwd())
from body_lib import *; import scipy.sparse.linalg as sl; from scipy.ndimage import uniform_filter as uf; from matplotlib.path import Path as MP
k=json.load(open('params.json',encoding='utf8'))['pin']; X0,Z0,N=k['x'],k['z'],k['N']; h=float(sys.argv[1]); ONLY=sys.argv[2:]
m0=load('B8R'); r0=k['bore']/2; YA,YB=34.,55.5; rf=lambda y,d: r0+d*np.clip((y-YA)/(YB-YA),0,2)
cone=cyl((X0,YA,Z0),(X0,56.,Z0),2*r0,2*rf(56.,.5)); print('flare g',round((m0.volume()-(m0-cone).volume())*RHO,2))
def run(m,d,tag):
    b=np.array(m.bounding_box()); assert abs(b[1]-32.6)<.1; lo=np.array([b[0]-h,b[1],b[2]-h]); n=np.ceil((b[3:]+[h,0,h]-lo)/h-1e-6).astype(int); xs=[lo[i]+h*(np.arange(n[i])+.5) for i in range(3)]; V=np.zeros(n,bool); G=np.stack(np.meshgrid(xs[0],xs[1],indexing='ij'),-1).reshape(-1,2)
    for i,z in enumerate(xs[2]): V[:,:,i]=(sum((MP(p).contains_points(G).astype(int) for p in m.slice(float(z)).to_polygons()),np.zeros(len(G),int))%2==1).reshape(n[0],n[1])
    from scipy.ndimage import label; L,c=label(V); V=L==np.bincount(L.ravel())[1:].argmax()+1; print(tag,'부피 비',round(V.sum()*h**3/m.volume(),3),V.sum(),flush=True)
    nu=.35; gp=np.array([-1,1])/np.sqrt(3); cn=np.array([[a,b_,c] for a in(0,1) for b_ in(0,1) for c in(0,1)]); sg=2*cn-1; D=np.zeros((6,6)); mu=1/(2*(1+nu)); D[:3,:3]=nu/((1+nu)*(1-2*nu)); D[range(3),range(3)]+=2*mu; D[range(3,6),range(3,6)]=mu; D*=2700
    def Bm(x):
        B=np.zeros((6,24))
        for a in range(8): s=sg[a]; q=1+s*x; X,Y,Z=np.array([s[0]*q[1]*q[2],s[1]*q[0]*q[2],s[2]*q[0]*q[1]])/8*2/h; B[:,3*a:3*a+3]=[[X,0,0],[0,Y,0],[0,0,Z],[Y,X,0],[0,Z,Y],[Z,0,X]]
        return B
    Ke=sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in((a,b_,c) for a in gp for b_ in gp for c in gp))*(h/2)**3; el=np.argwhere(V); N1=n+1; nid=lambda q:(q[...,0]*N1[1]+q[...,1])*N1[2]+q[...,2]; un,con=np.unique(nid(el[:,None]+cn[None]),return_inverse=True); con=con.reshape(-1,8); nn=len(un); ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24); edf=ed.ravel(); mul=lambda x:np.bincount(edf,(x[ed]@Ke).ravel(),3*nn)
    q=np.stack([un//(N1[1]*N1[2]),un//N1[2]%N1[1],un%N1[2]],-1)*h+lo; fr=np.flatnonzero(np.repeat(q[:,1]>lo[1]+.1,3)); dg=1/np.bincount(edf,np.tile(np.diag(Ke),len(el)),3*nn)[fr]
    def Kf(x): y=np.zeros(3*nn); y[fr]=x.ravel(); return mul(y)[fr]
    A=sl.LinearOperator((len(fr),)*2,Kf); Pc=sl.LinearOperator(A.shape,lambda x:dg*x.ravel()); c=np.stack([xs[i][el[:,i]] for i in range(3)],1); y0,y1=k['y']; rr=np.hypot(q[:,0]-X0,q[:,2]-Z0); idx=tuple(el.T); w3=max(3,int(round(2.1/h))|1); wm=np.maximum(uf(V.astype(float),w3),1e-9)
    P=dict(고름=lambda y:np.ones_like(y),기울기=lambda y:.5+(y-y0)/(y1-y0),끝=lambda y:np.clip((y-(y1-5))/5,0,1)); P.update({f'최대{r}배':(lambda y,L=2*(y1-y0)/r:np.clip((y-(y1-L))/L,0,1)) for r in (2.25,2.5,3.6)})      # 세모꼴: 바깥 끝이 평균의 r 배
    for pn,p in P.items():
        for up in(1,-1):
            lab=f'{tag}|{pn}|{"위" if up>0 else "아래"}'
            if ONLY and not any(o in lab for o in ONLY): continue
            sz=up*(q[:,2]-Z0)/np.maximum(rr,1e-9); on=(rr<rf(q[:,1],d)+1.1*h)&(sz>.35)&(q[:,1]>y0-.01); f=np.zeros((nn,3))
            for yy in np.unique(q[on,1].round(4)):
                s=on&(np.abs(q[:,1]-yy)<1e-3); w=sz[s]; w=w/(w*w).sum()*p(np.array([yy]))[0]; f[s,0]=w*(q[s,0]-X0)/rr[s]; f[s,2]=w*(q[s,2]-Z0)/rr[s]
            f*=N/abs(f[:,2].sum()); ym=(f[:,2]*q[:,1]).sum()/f[:,2].sum(); t0=time.time(); x,info=sl.cg(A,f.ravel()[fr],rtol=1e-4,maxiter=6000,M=Pc); U=np.zeros(3*nn); U[fr]=x; S_=U[ed]@(D@Bm(np.zeros(3))).T
            def pr(T6): T=np.zeros((len(el),3,3)); [(T.__setitem__((slice(None),a,b_),v),T.__setitem__((slice(None),b_,a),v)) for (a,b_),v in zip(((0,0),(1,1),(2,2),(0,1),(1,2),(0,2)),T6)]; return np.linalg.eigvalsh(T)[:,2]
            av=[]
            for j in range(6): z=np.zeros(tuple(n)); z[idx]=S_[:,j]; av.append((uf(z,w3)/wm)[idx])
            far=c[:,1]>34.2; o=[]
            for nm,v,lim in(('당김 2mm',pr(av),20.),('층사이 2mm',av[1],11.4),('층미끄럼',np.hypot(av[3],av[4]),11.4),('칸하나',pr(list(S_.T)),20.)): v=np.where(far,v,0); j=int(v.argmax()); o.append((nm,round(float(v[j]),2),'SF',round(lim/float(v[j]),2),c[j].round(1).tolist()))
            print(lab,'중심 y',round(float(ym),1),info,round(time.time()-t0),'s',o,flush=True)
run(m0,0,'지금'); run(m0-cone,.5,'나팔')
