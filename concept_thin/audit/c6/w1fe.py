"""own FE of W1 root y 411..500 from gcode density; skin at y 428.6. python w1fe.py hf hy yfix"""
import sys,time,numpy as np,scipy.sparse as sp,pyamg
from scipy.ndimage import label; from scipy.spatial import cKDTree
hf,hy,YF=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); t00=time.time(); d=np.load('d_W1.npz'); D=np.minimum(d['D'].astype(np.float32)/200,1.); lo,H=d['lo'],d['H']
seg=lambda a,b,s:np.linspace(a,b,max(1,int(round((b-a)/s)))+1)[:-1]
xe=np.r_[seg(180,206,1.3),seg(206,221,hf),seg(221,300.01,1.6),300.]; ye=np.r_[seg(411,424,1.),seg(424,433,hy),seg(433,YF,1.4),YF]; ze=np.r_[seg(59,75,1.3),seg(75,86.5,hf),seg(86.5,90,1.2),90.]; e=[xe,ye,ze]
def avg(D,k):
    q=lo[k]+H[k]*np.arange(D.shape[k]+1); C=np.concatenate([np.zeros_like(D.take([0],k)),np.cumsum(D,k,dtype=np.float32)],k)*np.float32(H[k]); E=np.clip(e[k],q[0],q[-1]); i=np.clip(np.searchsorted(q,E,side='right')-1,0,len(q)-2); f=(E-q[i])/H[k]; sh=[1,1,1]; sh[k]=-1; f=f.reshape(sh); V=C.take(i,k)*(1-f)+C.take(i+1,k)*f; return np.diff(V,axis=k)/np.diff(e[k]).reshape(sh)
R=avg(avg(avg(D,1),0),2); del D; ax=[(q[1:]+q[:-1])/2 for q in e]; n3=np.array(R.shape); os_=lambda y:(230+52*(y-301)/603,74-1.7*(y-301)/603)
X,Y,Z=np.meshgrid(*ax,indexing='ij'); ro=np.hypot(X-os_(Y)[0],Z-os_(Y)[1]); ri=np.hypot(X-207,Z-73.5); M=(R>.10)&(ro>8.0)&~((ri<9.9)&(Y<453)); lb,_=label(M); M=lb==np.bincount(lb[M]).argmax()
el=np.argwhere(M); idx=tuple(el.T); rho=np.minimum(R[idx],1); E=2700*rho; c=np.c_[X[idx],Y[idx],Z[idx]]; dm=np.stack([np.diff(e[k])[el[:,k]] for k in range(3)],1); vol=dm.prod(1); print('cells',len(el),'g',round((rho*vol).sum()*1.24e-3,1),flush=True)
s_=(np.abs(c[:,1]-428.6)<.3)&(np.abs(c[:,0]-213)<1.); print('skin check at x 213 y 428.6: z, density',sorted({(round(a,2),round(b,2)) for a,b in zip(c[s_][:,2],rho[s_])})[-8:])
nu=.35; C=np.zeros((6,6)); mu=1/(2*(1+nu)); C[:3,:3]=nu/((1+nu)*(1-2*nu)); C[range(3),range(3)]+=2*mu; C[range(3,6),range(3,6)]=mu; cn=np.array([[a,b,g] for a in(0,1) for b in(0,1) for g in(0,1)]); sg=2*cn-1
src=open('fe6.py',encoding='utf8').read(); exec(src[src.index('def B(x,s3):'):src.index('N=n3+1')])
N=n3+1; un,con=np.unique(((el[:,None]+cn[None])*np.array([N[1]*N[2],N[2],1])).sum(2),return_inverse=True); con=con.reshape(-1,8); nn=len(un); q=np.c_[xe[un//(N[1]*N[2])],ye[un//N[2]%N[1]],ze[un%N[2]]]; ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24); key=dm.round(5); uk,ik=np.unique(key,axis=0,return_inverse=True); ik=ik.ravel(); KK=[ke(u) for u in uk]; K=None
for i in range(0,len(ed),15000):
    a=ed[i:i+15000]; V=np.stack([KK[t].ravel() for t in ik[i:i+15000]])*E[i:i+15000,None]; m_=sp.csr_matrix((V.ravel(),(np.repeat(a,24,1).ravel(),np.tile(a,(1,24)).ravel())),(3*nn,3*nn)); K=m_ if K is None else K+m_
fix=np.repeat((q[:,1]>YF-1e-6),3); act=np.flatnonzero(~fix); Bn=np.zeros((3*nn,6)); g=q-q.mean(0); Bn[0::3,0]=Bn[1::3,1]=Bn[2::3,2]=1; Bn[0::3,3],Bn[1::3,3]=-g[:,1],g[:,0]; Bn[1::3,4],Bn[2::3,4]=-g[:,2],g[:,1]; Bn[0::3,5],Bn[2::3,5]=g[:,2],-g[:,0]; Ka=K[act][:,act].tocsr(); del K; ml=pyamg.smoothed_aggregation_solver(Ka,Bn[act],strength=('symmetric',dict(theta=.02)),max_coarse=500,coarse_solver='splu'); print('nodes',nn,round(time.time()-t00),flush=True)
def load(kind,s,a,b):
    rr,xc,zc=(ri,207.,73.5) if kind=='I' else (ro,None,None); r=rr[idx]; zc=73.5 if kind=='I' else os_(c[:,1])[1]; xc=207. if kind=='I' else os_(c[:,1])[0]; dz,dx=c[:,2]-zc,c[:,0]-xc; k=np.flatnonzero((dz*s>0)&(c[:,1]>a)&(c[:,1]<b)&(r<(10.2 if kind=='I' else 8.2)+1.3)&(rho>.3)); w=dz[k]*s/r[k]*vol[k]*rho[k]; w/= (w*abs(dz[k])/r[k]).sum(); f=np.zeros(3*nn)
    for i in range(8): np.add.at(f,3*con[k,i],w*dx[k]/r[k]/8); np.add.at(f,3*con[k,i]+2,w*dz[k]/r[k]/8)
    return f
tr=cKDTree(c); z_=(np.abs(c[:,1]-428.5)<4)&(c[:,0]>207)&(c[:,0]<220.5)&(c[:,2]>75.5)&(c[:,2]<86.3)
CS=[('dry .2 stiff, up',1,[('I',1,436,443,16),('I',1,443,450,157),('O',-1,411,412.5,-43)]),('dry .2 stiff, down',-1,[('I',-1,436,443,16),('I',-1,443,450,157),('O',1,411,412.5,-43)]),('dry .2 soft, down',-1,[('I',-1,436,443,20),('I',-1,443,450,127),('O',1,411,412.5,-47)])]
for nm,s,L in CS:
  for so in (1,-1):      # outer spar pushes the opposite (balance) or same side
    f=sum((abs(F)*load(kd,sd if kd=='I' else so*sd,a,b) for kd,sd,a,b,F in L)); res=[]; x=ml.solve(f[act],tol=1e-6,maxiter=1000,accel='cg',residuals=res); u=np.zeros(3*nn); u[act]=x; T=np.empty((len(ed),6)); ue=u[ed]
    for t,uu in enumerate(uk): k=ik==t; T[k]=(ue[k]@(C@B(np.zeros(3),uu)).T)*E[k,None]
    pl=np.flatnonzero(z_); sy=T[:,1]/rho; tn=np.linalg.eigvalsh(np.array([[T[:,0],T[:,3],T[:,5]],[T[:,3],T[:,1],T[:,4]],[T[:,5],T[:,4],T[:,2]]]).transpose(2,0,1))[:,2]/rho; o=[]
    for a,lim in((sy,11.4),(tn,20.)):
        j=pl[np.argmax(np.where(rho[pl]>.3,a[pl],0))]; bb=(0,0)
        for i in pl[np.argsort(-a[pl])[:800]]:
            w=tr.query_ball_point(c[i],1.); wt=rho[w]*vol[w]; 
            if wt.sum()>.8: bb=max(bb,(float((a[w]*wt).sum()/wt.sum()),i))
        o+= [round(lim/a[j],2),c[j].round(1).tolist(),round(float(rho[j]),2),'avg2',round(lim/max(bb[0],1e-9),2),c[bb[1]].round(1).tolist()]
    gl=(c[:,1]<452)&(rho>.3); sb=[(lim/ np.sort(np.where(gl,a,0))[-20]).round(2) for a,lim in((sy,11.4),(tn,20.))]; print(nm,'outer',so,'it',len(res),'layer',o[:6],'principal',o[6:],'whole root 20th worst cell',sb,round(time.time()-t00),flush=True)
