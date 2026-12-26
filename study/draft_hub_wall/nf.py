"""허브 살만의 마디 힘 (강성 x 변위) 으로 접착면 힘을 구함: 평형이 맞는 읽기. python nf.py 이름 모양 넣은힘"""
import selfcap,sys,pickle,types,time,numpy as np; n,pk,rc=sys.argv[1:4]; sys.path.insert(0,'vl/tools'); sys.argv=sys.argv[:1]; sys.stdout.reconfigure(encoding='utf8')
import fea_grid as Q, fea_core as C
K=pickle.load(open(f'work/{pk}.pkl','rb')); D=pickle.load(open(f'work/pocket_{n}.pkl','rb')); g=types.SimpleNamespace(**D['g']); u=D['U']['A'][0].astype(float); c0=np.array([182.6,352.3,77.7]); (_,(pr,fr)),=pickle.load(open(f'work/rec_{rc}.pkl','rb')).items()
g.n=4 if g.h==1 else 2; g.d=g.h/g.n; g.cell=np.stack(np.unravel_index(g.ck,g.D),1); c1=(np.arange(g.n)+.5)/g.n*2-1; g.sub=np.array([(a,b,c) for a in c1 for b in c1 for c in c1]); nn=len(u); g.nn=nn; g.locate=lambda p: Q.Grid.locate(g,p); lo,hi=g.lo,g.lo+g.D*g.h
X=np.zeros((nn,3)); X[g.con.ravel()]=(g.cx[:,None]+Q.ND[None]*g.h/2).reshape(-1,3)
ax=[lo[i]+(np.arange(g.D[i]*g.n)+.5)*g.d for i in range(3)]; H=Q.inside(*K['hub'],*ax); sc=np.stack(np.unravel_index(np.arange(g.n**3),(g.n,)*3),1); ix=(g.cell[:,None]*g.n+sc[None]); lab=H[tuple(ix.reshape(-1,3).T)].reshape(ix.shape[:2]); ce=np.where(lab.any(1))[0]
P,N,W=Q.surf_samples(*K['hub'],1.2); gp,gn,_=Q.surf_samples(*K['glue'],.8); d_,j=C.cKDTree(gp).query(P,k=6,workers=2); I=((d_<.5)&(np.einsum('nkj,nj->nk',gn[j],N)<-.9)).any(1)
w=lab[ce].astype(float); pc=g.cx[ce][:,None]+g.sub[None]*g.h/2; fr_=C.cKDTree(P[~I]); fn=N[~I]; fp=P[~I]
dd,jj=fr_.query(pc.reshape(-1,3),workers=2,distance_upper_bound=.6); o=np.isfinite(dd); sd=np.full(len(dd),1e9); sd[o]=np.abs(((pc.reshape(-1,3)[o]-fp[jj[o]])*fn[jj[o]]).sum(1)); w*=np.clip(sd/g.d+.5,0,1).reshape(w.shape)
print(n,'허브 칸',len(ce),'부피',round(w.sum()*g.d**3),flush=True)
A_=np.zeros((3*nn,6)); A_[0::3,0]=A_[1::3,1]=A_[2::3,2]=1; Xc=X-c0; A_[0::3,4]=Xc[:,2]; A_[0::3,5]=-Xc[:,1]; A_[1::3,3]=-Xc[:,2]; A_[1::3,5]=Xc[:,0]; A_[2::3,3]=Xc[:,1]; A_[2::3,4]=-Xc[:,0]; q_=np.linalg.lstsq(A_[::7*3+1],u.ravel()[::7*3+1],rcond=None)[0]; u=u-(A_@q_).reshape(-1,3); del A_; print('통째 움직임 뺀 뒤 가장 큰 변위',np.abs(u).max().round(3))
B0=Q.Grid.base(g,C.C0*C.E_PLA); iu=np.triu_indices(60); f=np.zeros((nn,3))
for k in range(0,len(ce),4000):
    c=ce[k:k+4000]; q=w[k:k+4000]@B0; M=np.zeros((len(c),60,60)); M[:,iu[0],iu[1]]=q; M[:,iu[1],iu[0]]=q; fe=np.einsum('cij,cj->ci',M,u[g.con[c]].reshape(-1,60)); np.add.at(f,g.con[c],fe.reshape(-1,20,3))
m=np.all((pr>lo)&(pr<hi),1); a=Q.Grid.fpoint(g,pr[m],fr[m]); r=f-a      # 남이 허브에 주는 힘 (접착 + 스파)
Pg,Ng,Wg=P[I],N[I],W[I]; ok=np.all((Pg>lo)&(Pg<hi),1); Pg,Ng,Wg=Pg[ok],Ng[ok],Wg[ok]; use=np.unique(g.con[ce]); r1=np.hypot(X[:,0]-c0[0],X[:,2]-c0[2]); edge=np.zeros(nn,bool)
if g.h<1: edge=(X<lo+.76).any(1)|(X>hi-.76).any(1)
dg,jg=C.cKDTree(Pg).query(X[use],workers=2); gl=(dg<1.26*g.h)&~edge[use]; sp=~gl&(r1[use]<10.2+1.5*g.h)&~edge[use]; ot=~gl&~sp&~edge[use]
def s(nm,q): F=r[q]; print(f'{nm:18s} 마디 {len(q):6d} 힘',F.sum(0).round(1),'모멘트 N·m',(np.cross(X[q]-c0,F).sum(0)/1e3).round(2),'크기 합',np.linalg.norm(F,axis=1).sum().round(1))
s('접착 쪽 마디',use[gl]); s('스파 구멍 마디',use[sp]); s('그 밖 (0 이어야)',use[ot]); s('자른 면',use[edge[use]]); s('모두',use); print('넣은 힘',a.sum(0).round(1),(np.cross(X-c0,a).sum(0)/1e3).round(2))
G=use[gl]; Pn,Nn=X[G],Ng[jg[gl]]; R=r[G]; nose=(Pn[:,0]<160)&(Pn[:,2]>67.3); y0,y1=K['pocketY']
for nm,q in(('코 전체',nose),('코 안쪽 8',nose&(Pn[:,1]<y0+8)),('코 바깥 8',nose&(Pn[:,1]>y1-8)),('안쪽 끝면',Nn[:,1]<-.7),('바깥 끝면',Nn[:,1]>.7),('윗면',Nn[:,2]>.3)):
    if q.any(): t=(R[q]*Nn[q]).sum(1); print(f'  {nm:10s} 당김-누름 {t.sum():7.1f} 힘 xyz',R[q].sum(0).round(1))
tn=C.cKDTree(Pn); tp=C.cKDTree(Pg)      # 둘레 반지름 안 마디 힘 / 같은 둘레 면 넓이
for c in((146.5,368.9,71.1),(147.2,338.4,69.9),(151.5,335.4,68.1),(146.7,340.7,71.1),(147.2,368.7,70.1),(146.5,335.7,71.1)):
    c=np.array(c); o=[]
    if not np.all((c>lo)&(c<hi)): continue
    for R_ in(1.,2.,3.):
        q=np.array(tn.query_ball_point(c,R_),int); p=np.array(tp.query_ball_point(c,R_),int)
        if len(q)<2 or len(p)<2: o.append('-'); continue
        F=R[q].sum(0); A=Wg[p].sum(); nv=(Ng[p]*Wg[p,None]).sum(0); nv/=np.linalg.norm(nv); t=F/A; a_=t@nv; h_=np.linalg.norm(t-a_*nv); o.append(f'{R_:.0f} mm: 넓이 {A:.1f} 수직 {a_:+.2f} 전단 {h_:.2f} 값 {5/max(np.hypot(max(a_,0),h_),1e-9):.2f}')
    print(' ',c.tolist(),' | '.join(o))
