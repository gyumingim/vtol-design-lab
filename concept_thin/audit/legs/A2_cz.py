"""Auditor's own FE of elbow B9. python fe.py F|R h tag [void=all|end|none] [cap=MPa] [kn= kt=]"""
import sys,json,time,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from scipy.ndimage import correlate1d
from manifold3d import Manifold,Mesh64
B='C:/Users/a3162/vtol_cad/audit_legs/body/'
c,h,tag=sys.argv[1],float(sys.argv[2]),sys.argv[3]; kw=dict(a.split('=') for a in sys.argv[4:]); VOID=kw.get('void','none'); CAP=float(kw.get('cap',0)); KN=float(kw.get('kn',56000)); KT=float(kw.get('kt',13000)); MOM=float(kw.get('M',25.4))*1e3
i='FR'.index(c); Q=json.load(open(B+'params.json',encoding='utf8'))['legs']['hoop']; C=np.array([Q['bar_x'][i],Q['bar_y'],Q['bar_z'][i]]); F=np.array(Q['foot'][i]); u=(F-C)/np.linalg.norm(F-C); t=np.array([0,1.,0]); X=-(u-(u@t)*t); X/=np.linalg.norm(X); R=np.c_[X,t,np.cross(X,t)]; ul=R.T@u
d=np.load(B+f'out/B9{c}.npz'); m=Manifold(Mesh64(((d['v']-C)@R).astype(float),d['f'].astype(np.uint64))); bb=np.array(m.bounding_box()); print('bbox local',bb.round(2),'ul',ul.round(4),'g',round(m.volume()*1.24e-3,2),flush=True)
S0,S1,SL=13.,50.,60.   # leg tube end, mouth, load plane
lo=np.array([min(bb[0],-SL-2),-60.,bb[2]]); lo[0]-=h; hi=np.array([bb[3]+h,bb[4]+1.,bb[5]]); n=np.ceil((hi-lo)/h-1e-6).astype(int); ax=[lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]
V=np.zeros(n,np.int8)
from matplotlib.path import Path
XY=np.stack(np.meshgrid(ax[0],ax[1],indexing='ij'),-1).reshape(-1,2)
for k,z in enumerate(ax[2]):
    o=np.zeros(len(XY),int)
    for p in m.slice(float(z)).to_polygons(): o+=Path(p).contains_points(XY)
    V[:,:,k]=(o%2).reshape(n[0],n[1])
G=np.stack(np.meshgrid(*ax,indexing='ij'),-1); s=G@ul; rl=np.linalg.norm(G-s[...,None]*ul,axis=-1); y=G[...,1]; rb=np.hypot(G[...,0],G[...,2])
pla=V==1; el=np.zeros(n,np.int8); el[pla]=1
# epoxy in bore oversize (roof gap, end relief) : cells empty in CAD, outside r 10.15, inside the enlarged bore
eb=(~pla)&(rb>10.15)&(rb<10.8)&(y>bb[1])&(y<bb[4])&(G[...,2]>0); el_=(~pla)&(rl>10.15)&(rl<11.6)&(s>S0)&(s<S1)&((G[...,2]>0)|(s<S0+9))
if VOID in('none','end'): el[eb&~pla]=4; el[el_]=4
if VOID=='end': el[el_&(s<24.)]=0      # injection hole is at s 24: pocket behind it stays an air bubble
bar=(rb<10.15)&(rb>7.); bar&=(y<bb[4]); leg=(rl<10.15)&(rl>9.)&(s>S0+1.5*h)&(s<SL)
el[bar]=3; el[leg&~bar]=2
print('cells',{k:int((el==k).sum()) for k in(1,2,3,4)},'PLA vol',round((el==1).sum()*h**3),'of',round(m.volume()),flush=True)
E={1:2700.,2:70000.,3:70000.,4:3500.}; nu=.35
I=np.argwhere(el>0); mt=el[tuple(I.T)]; Ee=np.array([0,E[1],E[2],E[3],E[4]])[mt]; N=n+1; NT=int(np.prod(N)); cn=np.array([[a,b,q] for a in(0,1) for b in(0,1) for q in(0,1)]); body=np.array([0,0,1,2,0])[mt]
gid=lambda p:(p[...,0]*N[1]+p[...,1])*N[2]+p[...,2]
un,con=np.unique(gid(I[:,None]+cn)+NT*body[:,None].astype(np.int64),return_inverse=True); con=con.reshape(-1,8); nn=len(un); g=un%NT; P=np.stack([g//(N[1]*N[2]),g//N[2]%N[1],g%N[2]],-1)*h+lo
sg=2*cn-1; la=nu/((1+nu)*(1-2*nu)); mu=1/(2*(1+nu)); D=np.zeros((6,6)); D[:3,:3]=la; D[[0,1,2],[0,1,2]]+=2*mu; D[[3,4,5],[3,4,5]]=mu
def Bm(x):
    q=np.zeros((6,24))
    for a in range(8):
        w=1+sg[a]*x; dx,dy,dz=np.array([sg[a][0]*w[1]*w[2],sg[a][1]*w[0]*w[2],sg[a][2]*w[0]*w[1]])/8*2/h; q[:,3*a:3*a+3]=[[dx,0,0],[0,dy,0],[0,0,dz],[dy,dx,0],[0,dz,dy],[dz,0,dx]]
    return q
gp=1/np.sqrt(3); Ke=sum(Bm(np.array([a,b,q])*gp).T@D@Bm(np.array([a,b,q])*gp) for a in(-1,1) for b in(-1,1) for q in(-1,1))*(h/2)**3
ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24); edf=ed.ravel()
# interface springs
SP=[]
for a in range(3):
    s0=[slice(None)]*3; s1=[slice(None)]*3; s0[a]=slice(None,-1); s1[a]=slice(1,None); A_,B_=el[tuple(s0)],el[tuple(s1)]
    for tb in(2,3):
        for side in(0,1):
            pl,tu=(A_,B_) if side==0 else(B_,A_); f=np.argwhere(np.isin(pl,(1,4))&(tu==tb))
            if not len(f): continue
            f=f+np.eye(3,dtype=int)[a]; o=np.insert(np.array([[0,0],[0,1],[1,0],[1,1]]),a,0,axis=1); nd=(f[:,None]+o).reshape(-1,3); SP.append(np.c_[gid(nd),np.full(len(nd),tb),np.full(len(nd),a)])
SP=np.concatenate(SP); ps=np.stack([SP[:,0]//(N[1]*N[2]),SP[:,0]//N[2]%N[1],SP[:,0]%N[2]],-1)*h+lo; dirn=np.where((SP[:,1]==2)[:,None],ul,np.array([0,1.,0])); rr=ps-(ps*dirn).sum(1)[:,None]*dirn; rr/=np.linalg.norm(rr,axis=1)[:,None]; w=h*h/4*np.abs(rr[np.arange(len(rr)),SP[:,2]])
key=SP[:,0]+NT*(SP[:,1]-1); uk,ix,inv=np.unique(key,return_index=True,return_inverse=True); W=np.bincount(inv,w); na=np.searchsorted(un,uk%NT); nb=np.searchsorted(un,uk); assert (un[nb]==uk).all() and (un[na]==uk%NT).all(); nr=rr[ix]; axd=dirn[ix]; tb=SP[ix,1]; k=W>1e-4*h*h; na,nb,nr,W,axd,tb=na[k],nb[k],nr[k],W[k],axd[k],tb[k]
for q,A in((2,np.pi*20.3*(S1-S0)),(3,np.pi*20.3*(bb[4]-bb[1]))): print('glue area body',q,round(W[tb==q].sum()),'expect about',round(A),flush=True)
free=P[:,1]>lo[1]+.01; free|=un//NT!=2; fm=np.repeat(free,3)
dK=np.bincount(edf,(Ee[:,None]*np.diag(Ke)).ravel(),3*nn)
fn=np.ones(len(W)); ft=np.ones(len(W))
def spr(Y): dd=Y[nb]-Y[na]; a=(dd*nr).sum(1); return a,dd-nr*a[:,None]
def mul(x):
    y_=x*fm; o=np.bincount(edf,((y_[ed]@Ke)*Ee[:,None]).ravel(),3*nn).reshape(-1,3); a,b=spr(y_.reshape(-1,3)); f=(nr*(a*KN*fn)[:,None]+b*(KT*ft)[:,None])*W[:,None]
    for j in range(3): o[:,j]+=np.bincount(nb,f[:,j],nn)-np.bincount(na,f[:,j],nn)
    o=o.ravel()*fm; return o+(~fm)*x
# two-level preconditioner
b8=((P-lo)/h+.01).astype(int)//8; bk=(un//NT)*10**9+b8[:,0]*10**6+b8[:,1]*1000+b8[:,2]; _,ag=np.unique(bk,return_inverse=True); nA=ag.max()+1; cw=np.bincount(ag); cc=np.stack([np.bincount(ag,P[:,j])/cw for j in range(3)],1); r=(P-cc[ag])/(4*h); Rm=np.zeros((nn,3,6)); Rm[:,[0,1,2],[0,1,2]]=1; Rm[:,1,3],Rm[:,2,3]=-r[:,2],r[:,1]; Rm[:,0,4],Rm[:,2,4]=r[:,2],-r[:,0]; Rm[:,0,5],Rm[:,1,5]=-r[:,1],r[:,0]; Rm*=fm.reshape(-1,3,1)
PP=sp.csr_matrix((Rm.ravel(),np.repeat(6*ag[:,None]+np.arange(6),3,0).ravel(),np.arange(0,18*nn+1,6)),(3*nn,6*nA))
Ac0=sp.csr_matrix((6*nA,6*nA)); 
for q in range(0,len(con),20000):
    e=slice(q,q+20000); T=np.zeros((len(con[e]),24,48)); 
    for a in range(8): T[:,3*a:3*a+3,6*a:6*a+6]=Rm[con[e][:,a]]
    K=np.einsum('nji,jk,nkl->nil',T,Ke,T,optimize=True)*Ee[e][:,None,None]; J=(6*ag[con[e]][:,:,None]+np.arange(6)).reshape(-1,48); Ac0=Ac0+sp.csr_matrix((K.ravel(),(np.repeat(J,48,1).ravel(),np.tile(J,(1,48)).ravel())),(6*nA,)*2)
def prec():
    kk=(nr[:,:,None]*nr[:,None]*((KN*fn-KT*ft)*W)[:,None,None]+np.eye(3)*(KT*ft*W)[:,None,None]); T=np.concatenate([Rm[nb],-Rm[na]],2); J=np.concatenate([6*ag[nb][:,None]+np.arange(6),6*ag[na][:,None]+np.arange(6)],1); K=np.einsum('nji,njk,nkl->nil',T,kk,T,optimize=True); Ac=Ac0+sp.csr_matrix((K.ravel(),(np.repeat(J,12,1).ravel(),np.tile(J,(1,12)).ravel())),(6*nA,)*2)
    dg=Ac.diagonal(); lu=sl.splu((Ac+sp.diags(np.where(dg>0,dg*1e-6,1.))).tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True))
    dd=np.zeros((nn,3)); kd=np.einsum('nii->ni',kk); 
    for j in range(3): dd[:,j]=np.bincount(nb,kd[:,j],nn)+np.bincount(na,kd[:,j],nn)
    dv=dK+dd.ravel(); dv[~fm]=1.; return lambda x: x/dv*1.+PP@lu.solve(PP.T@x)
en=np.flatnonzero((un//NT==1)&(P@ul>SL-1.6*h)); re=P[en]-np.outer(P[en]@ul,ul); sm=(P[en]@ul).mean(); e1=np.array([0,0,1.]); e2=np.cross(ul,e1); H=77.
def load(th,A):
    e=np.cos(th)*e1+np.sin(th)*e2; w=re@e; f=np.zeros((nn,3)); Mz=MOM-H*(sm-S0); f[en]+=np.outer(w/(w@w)*Mz,ul)-np.outer(np.full(len(en),H/len(en)),e)-ul*A/len(en); return f.ravel()
def solve(f,x0,M,tol=1e-4):
    k=[0]; x,inf=sl.cg(sl.LinearOperator((3*nn,)*2,mul,dtype=float),f*fm,x0=x0,rtol=tol,maxiter=4000,M=sl.LinearOperator((3*nn,)*2,M,dtype=float),callback=lambda _:k.__setitem__(0,k[0]+1)); assert inf==0; return x,k[0]
B0=D@Bm(np.zeros(3)); kp=mt==1; ip=tuple(I[kp].T); wv=np.zeros(tuple(n)); wv[ip]=1
wl=2./h; rk=int(np.ceil((wl-1)/2-1e-6)); ker=np.clip((wl+1)/2-np.abs(np.arange(-rk,rk+1)),0,1); ker/=ker.sum(); assert abs(ker.size)>0
def av(a):
    for j in range(3): a=correlate1d(a,ker,axis=j,mode='constant')
    return a
wa=av(wv)
def stress(x): return (x[ed]@B0.T)*Ee[:,None]
def p1(S): T=np.empty((len(S),3,3)); T[:,0,0],T[:,1,1],T[:,2,2]=S[:,0],S[:,1],S[:,2]; T[:,0,1]=T[:,1,0]=S[:,3]; T[:,1,2]=T[:,2,1]=S[:,4]; T[:,0,2]=T[:,2,0]=S[:,5]; return np.linalg.eigvalsh(T)[:,2]
def avgs(S):
    o=np.empty(S.shape)
    for j in range(6): a=np.zeros(tuple(n)); a[ip]=S[:,j]; o[:,j]=(av(a)/np.maximum(wa,1e-9))[ip]
    return o
cen=G[ip]
def judge(S,SA):
    o={}
    for nm,q in(('avg',SA),('cell',S)):
        for l,v,lim in(('p1',p1(q),20.),('zz',q[:,2],11.4),('shear',np.hypot(q[:,4],q[:,5]),11.4)): j=int(v.argmax()); o[nm+' '+l]=(round(lim/v[j],2),cen[j].round(1).tolist())
    return o
def glue(x):
    a,b=spr((x*fm).reshape(-1,3)); sn=a*KN*fn; st=np.linalg.norm(b,axis=1)*KT*ft; o={}
    for q,nm in((2,'leg'),(3,'bar')): k=tb==q; o[nm]=dict(shear_max=round(st[k].max(),1),peel_max=round(sn[k].max(),1),area_pct_over={v:round(100*W[k&(np.hypot(np.maximum(sn,0),st)>v)].sum()/W[k].sum(),2) for v in(2.5,5,10,20)},debonded_pct=round(100*W[k&(ft<.5)].sum()/W[k].sum(),1))
    return o,sn,st
t0=time.time(); M=prec(); res={}
if not CAP:
    U=[]; 
    for f in(load(0,0),load(np.pi/2,0),load(0,134)-load(0,0)): x,k=solve(f,None,M); U.append(x); print('solved',k,'it',round(time.time()-t0),'s',flush=True)
    SS=[stress(x)[kp] for x in U]; AA=[avgs(q) for q in SS]; wst={}
    for a in(0,1):
        for th in range(0,360,15):
            cf=(np.cos(np.radians(th)),np.sin(np.radians(th)),a); o=judge(sum(a_*q for a_,q in zip(cf,SS)),sum(a_*q for a_,q in zip(cf,AA)))
            for k_,v in o.items():
                if k_ not in wst or v[0]<wst[k_][0]: wst[k_]=(v[0],f'{th}{"+ax" if a else ""}',v[1])
    print('WORST',tag,c,h,'void',VOID,json.dumps(wst)); 
    for th in(0,90,180,270): print('  glue',th,json.dumps(glue(np.cos(np.radians(th))*U[0]+np.sin(np.radians(th))*U[1]+U[2])[0]))
else:      # cohesive glue: elastic to CAP, then linear softening with fracture energy GC (N/mm); damage kept; compression always carried
    GC=float(kw.get('gc',.1)); lf=2*GC*KT/CAP**2; print('cohesive: strength',CAP,'MPa  energy',GC*1000,'J/m2  ductility ratio',round(lf,1),flush=True); assert lf>1.05
    for th in [float(v) for v in kw.get('dirs','180,270').split(',')]:
        lam=np.ones(len(W)); x=None; fn[:]=1; ft[:]=1; t0=time.time()
        for sc in [float(v) for v in kw.get('sc','1,1.7,2.5').split(',')]:
            f=load(np.radians(th),134.)*sc; hist=[]
            for it in range(int(kw.get('nit',45))):
                M=prec(); x,k=solve(f,x,M,2e-4); a,b=spr((x*fm).reshape(-1,3)); q=np.hypot(np.maximum(a*KN,0),np.linalg.norm(b,axis=1)*KT)/CAP; l2=np.maximum(lam,q); sec=np.where(l2<=1,1.,np.clip((lf-l2)/(l2*(lf-1)),1e-4,1)); fn2=np.where(a<0,1.,sec); dch=(np.abs(sec-ft)*W).sum()/W.sum()+(np.abs(fn2-fn)*W).sum()/W.sum(); lam=l2; ft=sec; fn=fn2; hist.append(dch)
                if dch<4e-4: break
            S=stress(x)[kp]; r={}
            for q_,nm in((2,'leg'),(3,'bar')): k_=tb==q_; r[nm]=dict(softening_pct=round(100*W[k_&(lam>1)].sum()/W[k_].sum(),1),gone_pct=round(100*W[k_&(lam>=lf)].sum()/W[k_].sum(),1))
            print('COH',tag,c,h,'void',VOID,'dir',th,'load x',sc,'it',it+1,'last change',f'{dch:.1e}','SETTLED' if dch<4e-4 else 'STILL GROWING',json.dumps(r),'move mm',round(float(np.abs(x).max()),2),json.dumps(judge(S,avgs(S))),round(time.time()-t0),'s',flush=True)
            if dch>=2e-3: break
