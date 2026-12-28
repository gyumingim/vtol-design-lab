"""Own FE of the right C6 half (gcode density, explicit plate glue cells, DXF plates). python fe6.py h tag [gone] [weld] [stiffsleeve]"""
import sys,json,pickle,time,numpy as np,scipy.sparse as sp,shapely,pyamg
from scipy.ndimage import label; from scipy.spatial import cKDTree; from scipy.optimize import nnls
h=float(sys.argv[1]); tag=sys.argv[2]; op=set(sys.argv[3:]); t00=time.time()
TM=np.array(pickle.load(open('C6_R.pkl','rb'))['meta']['TM']); PL=json.load(open('plates.json')); d=np.load(('d_L' if 'L' in op else 'd_R')+'.npz'); D=np.minimum(d['D'].astype(np.float32)/200,1.); lo,H=d['lo'],d['H']
GP=.25 if 'g15' not in op else .15; f0,r0=900.79,917.29; f0,r0=900.792,917.292
def seg(a,b,s): n=max(1,int(round((b-a)/s))); return np.linspace(a,b,n+1)[:-1]
sl=lambda a:[a,a+.25,a+.75,a+1.25]
xe=np.r_[seg(862,886,1.2),seg(886,f0,h),sl(f0),seg(f0+1.5,r0,h),sl(r0),seg(r0+1.5,932,h),seg(932,950.01,1.2),950.]
ye=np.arange(0,46.,h); ze=np.arange(30.,90.,h); e=[xe,ye,ze]; hx=np.diff(xe); ax=[(q[1:]+q[:-1])/2 for q in e]; n3=np.array([len(q) for q in ax])
# exact cell average of the density grid
def avg(D,k):
    q=np.r_[lo[k]+H[k]*np.arange(D.shape[k]+1)]; C=np.concatenate([np.zeros_like(D.take([0],k)),np.cumsum(D,k)],k)*H[k]; E=np.clip(e[k],q[0],q[-1]); i=np.clip(np.searchsorted(q,E,side='right')-1,0,len(q)-2); f=(E-q[i])/H[k]; sh=[1,1,1]; sh[k]=-1; f=f.reshape(sh); V=C.take(i,k)*(1-f)+C.take(i+1,k)*f; dd=np.diff(e[k]).reshape(sh); return np.diff(V,axis=k)/dd
R=avg(avg(avg(D,0),1),2); del D
X,Y,Z=np.meshgrid(*ax,indexing='ij'); W=(np.stack([X,Y,Z],-1)-TM[:,3])@TM[:,:3]; px,v,w=W[...,0]-910.,W[...,1],W[...,2]; r=np.hypot(px,v); del W
tz=77-25/673*(X-222); rt=np.hypot(Y,Z-tz)
mat=np.zeros(n3,np.int8); mat[R>.12]=1; mat[(rt<14.14)&(X<895.3)]=0
YZ=np.meshgrid(ax[1],ax[2],indexing='ij'); pm=[]
for k,(f,x0) in enumerate((('FRONT',f0),('REAR',r0))):
    P=shapely.Polygon(PL[f]); P=P-shapely.Point(0,46.39).buffer(4.695) if f=='FRONT' else P; ins=shapely.contains_xy(P,*YZ); i0=int(np.argmin(abs(xe-x0))); assert abs(xe[i0]-x0)<1e-6
    ring=shapely.contains_xy(P.buffer(1.5*h),*YZ)&~ins
    for i,m in((i0,3),(i0+1,2),(i0+2,2),(i0+3,3)):
        mat[i][ins]=m
        if 'weld' not in op: mat[i][ring&(YZ[0]>0)]=0      # plate edge not bonded: only the two faces carry
    pm.append(i0)
for i,f,k in zip(pm,('FRONT','REAR'),('goneF','goneR')):
    if k in op: mat[(slice(i,i+4),shapely.contains_xy(shapely.Polygon(PL[f]),*YZ))]=0
if 'gone' in op: [mat.__setitem__((slice(i,i+4),shapely.contains_xy(shapely.Polygon(PL[f]),*YZ)),0) for i,f in zip(pm,('FRONT','REAR'))]
if 'gonec' in op: mat[mat==3]=5      # plate stays, glue replaced by rubber: 1/1000
S_=(r>5)&(r<6)&(w>5.5)&(w<48.3); mat[(r<=5)&(w>3)&(w<49.5)]=0; hole=(np.abs(w-16)<1.7)&(np.abs(px)<1.7); mat[S_&~hole]=4; mat[S_&hole]=0
nb=np.zeros(n3,bool); q=np.pad(mat==4,1)
Q=q; nb=Q[:-2,1:-1,1:-1]|Q[2:,1:-1,1:-1]|Q[1:-1,:-2,1:-1]|Q[1:-1,2:,1:-1]|Q[1:-1,1:-1,:-2]|Q[1:-1,1:-1,2:]; nb&=(mat==1)&(r>5.9)
lb,_=label(mat>0); main=np.bincount(lb[(mat==1)&(r<8)]).argmax(); print('dropped cells',int(((lb!=main)&(mat>0)).sum())); mat[lb!=main]=0
el=np.argwhere(mat>0); idx=tuple(el.T); m=mat[idx]; rho=np.where(m==1,np.minimum(R[idx],1),1.); nbe=nb[idx]
E=np.select([m==1,m==2,m==3,m==4,m==5],[2700*rho,45e3,1000.,20e3,1.]); gs=.15; E[nbe]=1/(gs/h/1000+(1-gs/h)/E[nbe])
hv=hx[el[:,0]]; vol=hv*h*h; cen=np.c_[ax[0][el[:,0]],ax[1][el[:,1]],ax[2][el[:,2]]]
print('cells',{int(k):int((m==k).sum()) for k in np.unique(m)},'PLA g half in box',round((rho*vol)[m==1].sum()*1.24e-3,1),'plate face glue mm2 (4 faces)',round((m==3).sum()*h*h),'sleeve face cells',int(nbe.sum()),flush=True)
nu=.35; C=np.zeros((6,6)); mu=1/(2*(1+nu)); C[:3,:3]=nu/((1+nu)*(1-2*nu)); C[range(3),range(3)]+=2*mu; C[range(3,6),range(3,6)]=mu
cn=np.array([[a,b,c] for a in(0,1) for b in(0,1) for c in(0,1)]); sg=2*cn-1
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
N=n3+1; nid=lambda q:(q[...,0]*N[1]+q[...,1])*N[2]+q[...,2]; un,con=np.unique(nid(el[:,None]+cn[None]),return_inverse=True); con=con.reshape(-1,8); nn=len(un)
q=np.c_[xe[un//(N[1]*N[2])],ye[un//N[2]%N[1]],ze[un%N[2]]]; ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24)
uh=np.unique(hv.round(6)); kk={a:ke(np.array([a,h,h])).ravel() for a in uh}; K=None; hr=hv.round(6)
for i in range(0,len(ed),15000):
    a=ed[i:i+15000]; V=np.stack([kk[t] for t in hr[i:i+15000]])*E[i:i+15000,None]; M=sp.csr_matrix((V.ravel(),(np.repeat(a,24,1).ravel(),np.tile(a,(1,24)).ravel())),(3*nn,3*nn)); K=M if K is None else K+M
print('nodes',nn,'nnz',K.nnz,round(time.time()-t00),'s',flush=True)
tube=(np.hypot(q[:,1],q[:,2]-(77-25/673*(q[:,0]-222)))<14.14+h*.75)&(q[:,0]<895.4); y0=q[:,1]<1e-6; print('tube nodes',tube.sum(),'split nodes',y0.sum())
Bn=np.zeros((3*nn,6)); c=q-q.mean(0); Bn[0::3,0]=Bn[1::3,1]=Bn[2::3,2]=1; Bn[0::3,3],Bn[1::3,3]=-c[:,1],c[:,0]; Bn[1::3,4],Bn[2::3,4]=-c[:,2],c[:,1]; Bn[0::3,5],Bn[2::3,5]=c[:,2],-c[:,0]
WB=np.array([5.4,10,16,27,38,43.5,48.4]); wc=(WB[1:]+WB[:-1])/2; nb_=len(wc); ew,ev,er,ep=(a[idx] for a in(w,v,r,px)); FV={}
for s in(1,-1):
    for b in range(nb_):
        k=np.flatnonzero((m==4)&(ev*s>0)&(ew>WB[b])&(ew<WB[b+1])&(er<5+.75*max(h,.6))); cs=ev[k]*s/er[k]; p=cs*vol[k]; dirv=(ep[k]/er[k])[:,None]*TM[:,0]+(ev[k]/er[k])[:,None]*TM[:,1]; p=p/(p*cs).sum(); f=np.zeros(3*nn)
        for a in range(8):
            for j in range(3): np.add.at(f,3*con[k,a]+j,p*dirv[:,j]/8)
        FV[s,b]=f
B0={a:(C@B(np.zeros(3),np.array([a,h,h]))) for a in uh}
SOL={}
for bc in 'SA':
    fx=np.repeat(tube,3); [fx.__setitem__(3*np.flatnonzero(y0)+j,True) for j in((1,) if bc=='S' else (0,2))]; act=np.flatnonzero(~fx); Ka=K[act][:,act].tocsr(); ml=pyamg.smoothed_aggregation_solver(Ka,Bn[act],strength=('symmetric',dict(theta=.02)),max_coarse=500,coarse_solver='splu'); x0={}
    for s in(1,-1):
        for b in range(nb_):
            if b not in(0,nb_-1): cz=np.zeros(2*nb_); cz[(0 if s==1 else nb_)+b]=1e3; SOL[bc,s,b]=(cz,0.); continue
            t0=time.time(); f=FV[s,b][act]; res=[]; x=ml.solve(f,x0=x0.get(s),tol=1e-6,maxiter=1200,accel='cg',residuals=res); x0[s]=x; u=np.zeros(3*nn); u[act]=x; T=np.empty((len(ed),6),np.float32); ue=u[ed]
            for a in uh: k=hr==a; T[k]=(ue[k]@B0[a].T)*E[k,None]
            SOL[bc,s,b]=(np.array([[FV[s2,b2]@u for b2 in range(nb_)] for s2 in(1,-1)]).ravel(),T); print(' ',bc,s,b,'it',len(res),f'{np.linalg.norm(Ka@x-f)/np.linalg.norm(f):.0e}','disp/N',f'{FV[s,b]@u:.2e}',round(time.time()-t0),'s',flush=True)
    del ml,Ka
del K
# rod beam 10/8 + 8/6, unilateral contact
def contact(bc,F,wF,s,g=.1):
    yw=np.arange(6.,wF+.5,1.); n=len(yw); EI=53700*np.pi/64*(10**4-8**4+(8**4-6**4)); Kb=np.zeros((2*n,2*n))
    for i in range(n-1): j=[2*i,2*i+1,2*i+2,2*i+3]; Kb[np.ix_(j,j)]+=EI*np.array([[12,6,-12,6],[6,4,-6,2],[-12,-6,12,-6],[6,2,-6,4]])
    Kb[range(0,2*n,2),range(0,2*n,2)]+=1e-6; f=np.zeros(2*n); f[-2]=F*s; P=np.zeros((nb_,2*n))
    for j in range(nb_): k=2*np.flatnonzero((yw>WB[j])&(yw<WB[j+1])); P[j,k]=1/len(k)
    Bm=P@np.linalg.solve(Kb,P.T); wf=P@np.linalg.solve(Kb,f); order=[(1,b) for b in range(nb_)]+[(-1,b) for b in range(nb_)]; Cf=np.array([SOL[bc,a,b][0] for a,b in order]); Cf=(Cf+Cf.T)/2
    G=np.vstack([np.eye(nb_),-np.eye(nb_)]); A=G@Bm@G.T+Cf; L=np.linalg.cholesky((A+A.T)/2+1e-9*np.eye(2*nb_)); p,_=nnls(L.T,-np.linalg.solve(L,g-G@wf),maxiter=20000); T=sum(p[i]*SOL[bc,a,b][1] for i,(a,b) in enumerate(order) if p[i]>1e-9); return T,p
pl=np.flatnonzero(m==1); gl=np.flatnonzero(m==3); sv=np.flatnonzero(nbe); tr=cKDTree(cen[pl]); nrm=((ep[sv]/er[sv])[:,None]*TM[:,0]+(ev[sv]/er[sv])[:,None]*TM[:,1]); tb=np.flatnonzero((m==1)&(np.hypot(cen[:,1],cen[:,2]-(77-25/673*(cen[:,0]-222)))<14.14+h*1.0)&(cen[:,0]<895))
def full(T): return np.array([[T[:,0],T[:,3],T[:,5]],[T[:,3],T[:,1],T[:,4]],[T[:,5],T[:,4],T[:,2]]]).transpose(2,0,1)
def trac(T,n): t=np.einsum('nij,nj->ni',full(T),n); sn=(t*n).sum(1); return np.hypot(np.linalg.norm(t-sn[:,None]*n,axis=1),np.maximum(sn,0)),sn
def patch(P,t,A,cell):
    n=max(1,int(round(A/cell))); 
    if len(P)<n: return 0,None
    T_=cKDTree(P); j=np.argsort(-t)[:3000]; _,i=T_.query(P[j],k=n); a=t[i].mean(1) if n>1 else t[i]; b=int(np.argmax(a)); return float(a[b]),P[j[b]].round(1).tolist()
off=(cen[pl][:,0]>866)&(cen[pl][:,0]<944); VB=None
def rate(T,nm):
    o={'case':nm}; Tp=T[pl]; r_=rho[pl]; ev_=np.linalg.eigvalsh(full(Tp)); s1=ev_[:,2]/r_; s3=-ev_[:,0]/r_; ly=Tp[:,1]/r_; sh=np.hypot(Tp[:,3],Tp[:,4])/r_
    for k,a,lim in(('tens',s1,20.),('comp',s3,20.*2.5),('layer',ly,11.4),('lshear',sh,11.4)):
        a=np.where(off,a,0); j=int(a.argmax()); o[k]=[round(lim/a[j],2),cen[pl[j]].round(1).tolist(),round(float(r_[j]),2)]; best=(0,0)
        wt=r_*vol[pl]
        for j in np.argsort(-a)[:500]:
            i=tr.query_ball_point(cen[pl[j]],1.0)
            if vol[pl[i]].sum()<1.6: i=tr.query_ball_point(cen[pl[j]],1.25)
            if vol[pl[i]].sum()<1.6: continue
            best=max(best,(float((a[i]*wt[i]).sum()/wt[i].sum()),j))
        o[k+'2']=[round(lim/max(best[0],1e-9),2),cen[pl[best[1]]].round(1).tolist()]
    if len(gl):
        Tg=T[gl]; t=np.hypot(np.hypot(Tg[:,3],Tg[:,5]),np.maximum(Tg[:,0],0)); xg=cen[gl][:,0].round(2); o['plate_glue']={}
        for x in np.unique(xg):
            k=xg==x; P=cen[gl][k]; o['plate_glue'][float(x)]={A:(round(2.5/patch(P,t[k],A,h*h)[0],2),patch(P,t[k],A,h*h)[1]) for A in(.1,5.6,25,88)}
    t,sn=trac(T[sv],nrm); o['sleeve_glue']={A:(round(2.5/patch(cen[sv],t,A,1614/len(sv))[0],2),patch(cen[sv],t,A,1614/len(sv))[1]) for A in(.1,5.6,25,88)}
    c=cen[tb]; n=np.c_[0*c[:,0],c[:,1],c[:,2]-(77-25/673*(c[:,0]-222))]; n/=np.linalg.norm(n,axis=1)[:,None]; t,sn=trac(T[tb],n); o['tube_glue']={A:(round(2.5/patch(c,t,A,np.pi*14.14*33/len(tb))[0],2),patch(c,t,A,np.pi*14.14*33/len(tb))[1]) for A in(25,88)}
    for k,nm_ in((2,'plate_MPa'),(4,'sleeve_MPa')):
        if (m==k).any(): a=np.abs(np.linalg.eigvalsh(full(T[m==k]))).max(1); o[nm_]=round(float(a.max()),1)
    return o
out=[]
for s in(1,-1):
    G={}
    for bc in 'SA': G['f',bc],p=contact(bc,16.2,197.,s); G['h',bc],p2=contact(bc,50.,167.,s); print('contact N flight',bc,s,p.round(0).tolist(),'hand',p2.round(0).tolist(),flush=True)
    G['l','S'],_=contact('S',3.4e3/149,197.,s)
    for nm,T in(('land',G['l','S']),('flight sym',G['f','S']),('rudder',G['f','A']),('one side',(G['f','S']+G['f','A'])/2),('hand one',(G['h','S']+G['h','A'])/2),('hand both',G['h','S'])):
        o=rate(T,nm); o['dir']=s; out.append(o); print(json.dumps(o),flush=True)
json.dump(out,open(f'r_{tag}.json','w')); print('done',round(time.time()-t00))
