"""C3 바깥 스파 자리 (y 411) 를 G-code 의 채워진 비율로 푼 것. python c3_seat.py h R|L 이름 [fl=반지름,길이/반지름,길이...] [d=C3I 파일,C3O 파일] [b=끝 8 mm 를 나누는 띠 수] -> out/c3seat_<이름>.json
감사 담당의 seatc.py 를 옮겨 온 것 (식 그대로). 더한 것: fl = 구멍 입구를 나팔꼴로 벌린 만큼 띠마다 틈을 더함. 구멍 풀 없음, y 411 면 풀 없음, 마찰 없음, y 391 은 붙음."""
import sys; sys.path.insert(0,"C:/Users/a3162/vtol_cad/joints_pylib")      # 노트북에만 있는 pyamg
import time,numpy as np,scipy.sparse as sp,pyamg
from scipy.ndimage import label; from scipy.spatial import cKDTree
import json; kv=dict(q.split('=') for q in sys.argv[4:]); FLS=[[float(v) for v in q.split(',')] for q in kv.get('fl','0,1').split('/')]; DN=kv.get('d','c3d_C3I_R,c3d_C3O_R').split(','); wh,h,SPB,sd='seat',float(sys.argv[1]),0,sys.argv[2]; t00=time.time()
a,b=[np.load(f'out/{q}.npz') for q in DN]; lo,H=a['lo'],a['H']; D=np.concatenate([a['D'],b['D']],1).astype(np.float32)/200; D=np.minimum(D,1.)
seg=lambda a,b,s:np.linspace(a,b,max(1,int(round((b-a)/s)))+1)[:-1]

xe=np.r_[seg(212,224,1.2),seg(224,254,h),seg(254,270.01,1.4),270.]; ye=np.r_[seg(368,390,2.),seg(390,403,1.4),seg(403,411.0,h),411.]; ye=np.unique(ye.round(6)); ze=np.r_[seg(58,62,1.),seg(62,86.5,h),seg(86.5,91,1.),91.]; e=[xe,ye,ze]; OX=lambda y:230+52*(y-301)/603; OZ=lambda y:74-1.7*(y-301)/603
def avg(D,k):
    q=lo[k]+H[k]*np.arange(D.shape[k]+1); C=np.concatenate([np.zeros_like(D.take([0],k)),np.cumsum(D,k,dtype=np.float32)],k)*np.float32(H[k]); E=np.clip(e[k],q[0],q[-1]); i=np.clip(np.searchsorted(q,E,side='right')-1,0,len(q)-2); f=(E-q[i])/H[k]; s=[1,1,1]; s[k]=-1; f=f.reshape(s); V=C.take(i,k)*(1-f)+C.take(i+1,k)*f; return np.diff(V,axis=k)/np.diff(e[k]).reshape(s)
R=avg(avg(avg(D,1),0),2); del D; ax=[(q[1:]+q[:-1])/2 for q in e]; n3=np.array(R.shape); X,Y,Z=np.meshgrid(*ax,indexing='ij'); ro=np.hypot(X-OX(Y),Z-OZ(Y)); rs=np.hypot(X-207,Z-73.5)
M=(R>.06)&(ro>8.0)&(rs>9.9); lb,_=label(M); M=lb==np.bincount(lb[M]).argmax()
el=np.argwhere(M); idx=tuple(el.T); rho=np.minimum(R[idx],1); E=2700*rho; c=np.c_[X[idx],Y[idx],Z[idx]]; dm=np.stack([np.diff(e[k])[el[:,k]] for k in range(3)],1); vol=dm.prod(1); print(wh,h,SPB,sd,'cells',len(el),'g',round((rho*vol).sum()*1.24e-3,1),flush=True)
nu=.35; C=np.zeros((6,6)); mu=1/(2*(1+nu)); C[:3,:3]=nu/((1+nu)*(1-2*nu)); C[range(3),range(3)]+=2*mu; C[range(3,6),range(3,6)]=mu; cn=np.array([[a,b,g] for a in(0,1) for b in(0,1) for g in(0,1)]); sg=2*cn-1
def B(x,s3):
    o=np.zeros((6,24))
    for a in range(8):
        q=1+sg[a]*x; dN=sg[a]*np.array([q[1]*q[2],q[0]*q[2],q[0]*q[1]])/4/s3; X_,Y_,Z_=dN; o[:,3*a:3*a+3]=[[X_,0,0],[0,Y_,0],[0,0,Z_],[Y_,X_,0],[0,Z_,Y_],[Z_,0,X_]]
    return o
def ke(s3):      # Wilson incompatible modes condensed, so thin glue cells do not lock
    g=1/np.sqrt(3); K=np.zeros((24,24)); Ku=np.zeros((24,9)); Kk=np.zeros((9,9)); J=np.prod(s3)/8
    for a in(-g,g):
        for b in(-g,g):
            for c in(-g,g):
                x=np.array([a,b,c]); b_=B(x,s3); G=np.zeros((6,9))
                for i in range(3):
                    dv=np.zeros(3); dv[i]=-2*x[i]*2/s3[i]; o=np.zeros((6,3)); X_,Y_,Z_=dv; o[:]=[[X_,0,0],[0,Y_,0],[0,0,Z_],[Y_,X_,0],[0,Z_,Y_],[Z_,0,X_]]; G[:,3*i:3*i+3]=o
                K+=b_.T@C@b_*J; Ku+=b_.T@C@G*J; Kk+=G.T@C@G*J
    return K-Ku@np.linalg.solve(Kk,Ku.T)
N=n3+1; un,con=np.unique(((el[:,None]+cn[None])*np.array([N[1]*N[2],N[2],1])).sum(2),return_inverse=True); con=con.reshape(-1,8); nn=len(un); q=np.c_[xe[un//(N[1]*N[2])],ye[un//N[2]%N[1]],ze[un%N[2]]]; ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24); uk,ik=np.unique(dm.round(5),axis=0,return_inverse=True); ik=ik.ravel(); KK=[ke(u) for u in uk]; K=None
for i in range(0,len(ed),15000):
    a=ed[i:i+15000]; V=np.stack([KK[t].ravel() for t in ik[i:i+15000]])*E[i:i+15000,None]; m_=sp.csr_matrix((V.ravel(),(np.repeat(a,24,1).ravel(),np.tile(a,(1,24)).ravel())),(3*nn,3*nn)); K=m_ if K is None else K+m_
fx=(q[:,1]<368.01)|(q[:,0]<212.01)|(q[:,0]>269.99); fix=np.repeat(fx,3)
if SPB:   # spar holds the bore walls in z (y 382-409)
    s_=(np.hypot(q[:,0]-207,q[:,2]-73.5)<10.2+.75*1.6)&(q[:,1]>382)&(q[:,1]<409); fix[3*np.flatnonzero(s_)+2]=True; print('spar nodes',s_.sum())
act=np.flatnonzero(~fix); Bn=np.zeros((3*nn,6)); g=q-q.mean(0); Bn[0::3,0]=Bn[1::3,1]=Bn[2::3,2]=1; Bn[0::3,3],Bn[1::3,3]=-g[:,1],g[:,0]; Bn[1::3,4],Bn[2::3,4]=-g[:,2],g[:,1]; Bn[0::3,5],Bn[2::3,5]=g[:,2],-g[:,0]; Ka=K[act][:,act].tocsr(); del K; ml=pyamg.smoothed_aggregation_solver(Ka,Bn[act],strength=('symmetric',dict(theta=.02)),max_coarse=500,coarse_solver='splu'); print('nodes',nn,round(time.time()-t00),flush=True)


from scipy.optimize import nnls; from scipy.linalg import cholesky,solve_triangular
ED=[372,381,390,396,402,405.75,408,409.5,411.] if 'b' not in kv else [372,381,390,396,399.5,*np.linspace(403,411,1+int(kv['b']))]; BS=list(zip(ED[:-1],ED[1:])); nb=len(BS); r=ro[idx]; d1=c[:,0]-OX(c[:,1]); dz=c[:,2]-OZ(c[:,1]); tr=cKDTree(c); FF=[];UU=[]; x=None; CA=f"out/slice/seatu_{h:g}_{sd}_{'_'.join(DN)}_{nb}.npz"; import os; os.makedirs('out/slice',exist_ok=True); np.savez(CA.replace('seatu','seatg'),c=c,rho=rho,vol=vol,r=r,BS=np.array(BS),dm=dm)      # 띠 단위 해를 노트북에 남겨 나팔 크기만 바꿀 때 다시 안 품
for s_ in(1,-1) if not os.path.exists(CA) else ():
    for y0,y1 in BS:
        f=np.zeros(3*nn); k=np.flatnonzero((c[:,1]>y0)&(c[:,1]<y1)&(r<8.15+h*.9)&(rho>.3)&(dz*s_>0)); w=dz[k]/r[k]*s_*vol[k]; w/=(w*dz[k]/r[k]*s_).sum()
        for i in range(8): np.add.at(f,3*con[k,i],w*d1[k]/r[k]/8); np.add.at(f,3*con[k,i]+2,w*dz[k]/r[k]/8)
        x=ml.solve(f[act],tol=1e-6,maxiter=1000,accel='cg'); u=np.zeros(3*nn); u[act]=x; FF.append(f); UU.append(u)
print('unit done',round(time.time()-t00),flush=True)
Ch=np.array([[a@b for b in UU] for a in FF]) if FF else np.load(CA)['Ch']; print('k N/mm/mm per band up',[round(1/Ch[j,j]/(BS[j][1]-BS[j][0])) for j in range(nb)],flush=True)
def stress(u):
    T=np.empty((len(ed),6)); ue=u[ed]
    for t,uu in enumerate(uk): k=ik==t; T[k]=(ue[k]@(C@B(np.zeros(3),uu)).T)*E[k,None]
    return T
if FF: TT=np.stack([stress(u).astype(np.float32) for u in UU]); os.makedirs('out/slice',exist_ok=True); np.savez(CA,Ch=Ch,TT=TT)
else: TT=np.load(CA)['TT']
own=(c[:,1]>394)&(abs(c[:,0]-240)<20)&(rho>.3)
n=111; EC=55e3; EI=EC*np.pi/64*(16**4-14**4); GA=5e3*.5*np.pi/4*(16**2-14**2)
def beamK():
    p=12*EI/GA; a=EI/(1+p); k=a*np.array([[12,6,-12,6],[6,4+p,-6,2-p],[-12,-6,12,-6],[6,2-p,-6,4+p]]); K=np.zeros((2*n,2*n))
    for i in range(n-1): K[2*i:2*i+4,2*i:2*i+4]+=k
    return K+np.diag(np.tile([1e-3,1.],n))
Ki=np.linalg.inv(beamK())
def case(M,V,dirn,gap,soft):
    f=np.zeros(2*n); f[-2]=V*dirn; f[-1]=M*1e3*dirn; rows=[];Cd=[]
    far=[y for y in range(302,372,3)]; m=2*nb+2*len(far); W=np.zeros((m,2*n)); CC=np.zeros((m,m)); CC[:2*nb,:2*nb]=Ch
    for a,s_ in enumerate((1,-1)):
        for j,(y0,y1) in enumerate(BS): yy=(y0+y1)/2-301; i=int(yy); W[a*nb+j,2*i]=s_*(i+1-yy); W[a*nb+j,2*i+2 if i+1<n else 2*i]+=s_*(yy-i)
        for j,y in enumerate(far): k=2*nb+a*len(far)+j; W[k,2*(y-301)]=s_; CC[k,k]=1/160/3
    A=CC*soft+W@Ki@W.T; g_=np.full(m,float(gap)); g_[:2*nb]+=np.tile([FL[0]*max(0.,((a_+b_)/2-411+FL[1])/FL[1]) for a_,b_ in BS],2); b=W@(Ki@f)-g_; A=(A+A.T)/2+1e-9*np.eye(m); L=cholesky(A,lower=True); q=nnls(L.T,solve_triangular(L,b,lower=True),maxiter=20000)[0]; return q
def ev(T):
    S=np.array([[T[:,0],T[:,3],T[:,5]],[T[:,3],T[:,1],T[:,4]],[T[:,5],T[:,4],T[:,2]]]).transpose(2,0,1)/rho[:,None,None]; w3=np.linalg.eigvalsh(S); o=[]
    for lab,a,lim in(('tension',w3[:,2],20.),('compr',-w3[:,0],20.),('layer pull',S[:,1,1],11.4),('layer shear',np.hypot(S[:,0,1],S[:,1,2]),11.4)):
        pl=np.flatnonzero(own); j=pl[np.argmax(a[pl])]; bb=(0,j)
        for i in pl[np.argsort(-a[pl])[:500]]:
            w=np.array(tr.query_ball_point(c[i],1.24)); wt=rho[w]*vol[w]      # ball of 2 mm cube volume
            if wt.sum()>3.: bb=max(bb,(float((a[w]*wt).sum()/wt.sum()),i))
        o.append(f'{lab} {lim/max(bb[0],1e-9):.2f} (cell {lim/a[j]:.2f}) @{c[bb[1]].round(1).tolist()}')
    return ' | '.join(o)
import itertools; O=[]
for FL in FLS:
  for M,V in((16.0,64.),(19.1,67.)):
    for dirn in(1,-1):
        for gap in(0.,.1,.2):
            q=case(M,V,dirn,gap,1.); up,dn=q[:nb],q[nb:2*nb]; T=np.einsum('i,ijk->jk',q[:2*nb],TT); t=ev(T); O.append(dict(fl=FL,M=M,V=V,dir=dirn,gap=gap,bands=np.maximum(up,dn).round(1).tolist(),res=t)); print(f'fl {FL} M {M} dir {dirn} gap {gap} | bands {np.maximum(up,dn).round().tolist()} |',t,flush=True)
json.dump(dict(h=h,side=sd,d=DN,rows=O),open(f'out/c3seat_{sys.argv[3]}.json','w',encoding='utf8'),ensure_ascii=False,indent=0)
