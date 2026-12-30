"""꼬리관 비틀림 이음 견줌. 감사의 tub.py (자, 하중, 재료, 접촉) 를 그대로 쓰고 층·재료·핀 자리만 바꿈. 풀과 플라스틱 없음.
python tj.py CASE Ls ; CASE 표는 아래 CS. 모두 56 N·m, 접촉이 자리잡으면 힘에 비례 (69 는 x1.232)"""
import sys,os; os.chdir(os.path.dirname(os.path.abspath(__file__))); case=sys.argv[1]; Ls,GA=(list(map(float,sys.argv[2].split('g')))+[0.])[:2]      # 1.2g0.05 = 알루미늄 구멍만 반지름 0.05 헐거움
C_='cfrp'; A_='al'
# bodies: [(x0,x1,r0,r1,mat)...] per separate body; pins x; collar outer radius (0 = none)
S0=[(223.5,248.5,9,11,C_),(297.5,322.5,9,11,C_)]; full=[(222,335,11,14,C_),(222,335,14,15,C_)]
CS=dict(base=([S0+full],(236,310),0),
 Bbond=([S0+[(222,335,11,14,C_),(222,335,14,15,A_)]],(236,310),0),
 Bfree=([S0+[(222,335,11,14,C_)],[(222,335,14.01,15,A_)]],(236,310),0),
 Balone=([[(222,335,14,15,A_)]],(236,310),0),
 Abond=([full+[(223.5,322.5,9,11,A_)]],(236,310),0),
 Afree=([full,[(223.5,322.5,9,10.99,A_)]],(236,310),0),
 Aalone=([[(223.5,322.5,9,11,A_)]],(236,310),0),
 G=([S0+full],(236,310),6.),
 GBfree=([S0+[(222,335,11,14,C_)],[(222,335,14.01,15,A_)]],(236,310),6.),
 GBalone=([[(222,335,14,15,A_)]],(236,310),6.),
 B2free=([S0+[(222,335,11,14,C_)],[(222,335,14.01,16,A_)]],(236,310),0),
 B2alone=([[(222,335,14,16,A_)]],(236,310),0),
 B3=([[(222,335,11,14,C_)],[(224,328,14.01,16,A_)]],(236,310),0),
 B4=([[(222,335,12,14,C_)],[(224,328,14.01,16,A_)]],(236,310),0),
 B4a=([[(224,328,14,16,A_)]],(236,310),0),
 B5=([[(222,335,12,14,C_)],[(224,328,14.01,15.5,A_)]],(236,310),0),
 B4b=([[(222,335,12,14,C_),(224,328,14,16,A_)]],(236,310),0),
 AB2=([[(222,335,12,14,C_)],[(224,322,10,11.99,A_)],[(222,335,14.01,15,A_)]],(236,310),0),
 A3=([[(222,335,12,15,C_)],[(224,322,9,11.99,A_)]],(236,310),0),
 C322=([[(223.5,248.5,9,11,C_),(309.5,334.5,9,11,C_)]+full],(236,322),0))
if case=='sum': sys.exit()
bodies,PX,RC=CS[case]
import numpy as np
MESH='mesh' in sys.argv; import os; W=os.environ.get; HL=float(W('HL','34.4')); YA=float(W('YA','28.2')); YB=float(W('YB','34.4')); PE=float(W('PE','114e3')); GCF=float(W('GCF','0')); NET=float(W('NET','0'))
if MESH: import gmsh
ZC=lambda x:76.48+(73.73-76.48)*(x-236)/74; p0=np.array([222.,0,ZC(222)]); dd=np.array([1.,0,(73.73-76.48)/74]); RH=RC or 4.
def out():
    t,xyz,_=gmsh.model.mesh.getNodes(); ix=np.zeros(int(t.max())+1,int); ix[t]=np.arange(len(t)); X=xyz.reshape(-1,3); e,n=gmsh.model.mesh.getElementsByType(11); T=ix[n.astype(int)].reshape(-1,10); F=[]
    for d,s in gmsh.model.getEntities(2):
        if len(gmsh.model.getAdjacencies(2,s)[0])!=1: continue      # 안쪽 경계는 뺌
        F.append(ix[gmsh.model.mesh.getElementsByType(9,s)[1].astype(int)].reshape(-1,6))
    u=np.unique(T); r=-np.ones(len(X),int); r[u]=np.arange(len(u)); return dict(x=X[u],T=r[T],F=r[np.concatenate(F)])
def go():
    gmsh.initialize(); [gmsh.option.setNumber(k,v) for k,v in {'General.Terminal':0,'General.NumThreads':1,'Mesh.ElementOrder':2,'Mesh.SecondOrderLinear':1,'Mesh.Algorithm3D':10,'Mesh.Optimize':1,'Mesh.MeshSizeFromCurvature':0,'Mesh.MeshSizeExtendFromBoundary':0,'Mesh.MeshSizeFromPoints':0}.items()]
if MESH: o=gmsh.model.occ
def cyl(a,b,r): A=p0+dd*(a-222); B=p0+dd*(b-222); return (3,o.addCylinder(*A,*(B-A),r))
def tube(L):
    go(); v=[]
    for a,b,r0,r1,m in L: v+=o.cut([cyl(a,b,r1)],[cyl(a-1,b+1,r0)])[0]
    if len(v)>1: v=o.fragment(v[:1],v[1:])[0]
    H=[(286,73,7.4)]+[(x,ZC(x),RH) for x in PX]; o.cut(v,[(3,o.addCylinder(x,-30,z,0,60,0,r)) for x,z,r in H]); o.synchronize(); f=gmsh.model.mesh.field; q=[]
    for x,z,r in H: c=f.add('MathEval'); f.setString(c,'F',f'{Ls}+0.35*Fabs(sqrt((x-{x})^2+(z-{z})^2)-{r})'); q.append(c)
    m=f.add('Min'); f.setNumbers(m,'FieldsList',q); f.setAsBackgroundMesh(m); gmsh.option.setNumber('Mesh.MeshSizeMax',4); gmsh.model.mesh.generate(3); R=out(); gmsh.finalize(); return R
def pins():
    go()
    for x in PX:
        a=[(3,o.addCylinder(x,-HL,ZC(x),0,2*HL,0,4.))]
        if RC: o.fragment(a,o.cut([(3,o.addCylinder(x,-15.5,ZC(x),0,31,0,RC))],[(3,o.addCylinder(x,-20,ZC(x),0,40,0,4.))])[0])
    o.synchronize(); gmsh.option.setNumber('Mesh.MeshSizeMax',1.6); gmsh.model.mesh.generate(3); R=out(); gmsh.finalize(); return R
nb=len(bodies); nm=lambda i: f'm_{case}_{Ls}_{i}.npz' if i<nb else f'm_{case}_{Ls}_{i}_{HL}.npz'
if MESH:
    for i,p in enumerate([tube(b) for b in bodies]+[pins()]): np.savez(nm(i),**p); print(nm(i),len(p['x']),len(p['T']),flush=True)
    sys.exit()
P=[dict(np.load(nm(i))) for i in range(nb+1)]
src=open('tub.py',encoding='utf8').read(); sys.argv=['tub.py']; HD=src[:src.index("ns={}")]; exec(HD.replace("os.chdir(os.path.dirname(os.path.abspath(__file__)))","0"))
s2=open('so2.py',encoding='utf8').read(); off=np.cumsum([0]+[len(p['x']) for p in P])*3; nd=off[-1]; exec(s2[s2.index("tq=np.array"):s2.index("tb=P[2]")])
RAD=[sorted((r0,r1,x0,x1,m) for x0,x1,r0,r1,m in b) for b in bodies]
def isal(ip,x):
    _,rr,_=axr(x); k=np.zeros(len(x),bool)
    for r0,r1,x0,x1,m in RAD[ip]:
        if m=='al': k|=(rr>r0-.02)&(rr<r1+.02)      # 요소 가운데는 면이 곧아 조금 안쪽
    return k
def Dm(ip,x):
    if ip<nb: D=tubeD(x); k=isal(ip,x); D[k]=iso(70e3,.33); return D
    D=np.repeat(iso(PE,.3)[None],len(x),0)
    if RC: xc=np.array(PX)[abs(x[:,[0]]-np.array(PX)).argmin(1)]; D[np.hypot(x[:,0]-xc,x[:,2]-ZC(xc))>3.98]=iso(70e3,.33)
    return D
KB=sp.csr_matrix((nd,nd))
for ip,p in enumerate(P):
    for c0 in range(0,len(p['T']),1500):
        ch=slice(c0,c0+1500); X,v,dl=grads(p,ch); D=Dm(ip,X.mean(1)); K=0
        for l in np.full((4,4),be)+np.eye(4)*(al-be): B=Bq(dl,l); K=K+np.einsum('eji,ejk,ekl,e->eil',B,D,B,v/4,optimize=True)
        d=(p['T'][ch][:,:,None]*3+np.arange(3)).reshape(-1,30)+off[ip]; u_=np.repeat(d[:,:,None],30,2),np.repeat(d[:,None,:],30,1); m=u_[0]<=u_[1]; KB=KB+sp.coo_matrix((K[m],(u_[0][m],u_[1][m])),(nd,nd)).tocsr()
KB=KB+sp.eye(nd)*1e-3; say(case,'Ls',Ls,'dofs',nd,'vol cm3',[round(float(grads(p,slice(None))[1].sum())/1e3,2) for p in P]); Xp,_,_=facets(P[nb]); ST=[];NT=[];AT=[];XT=[];BT=[]
for ip in range(nb):
    X,n,A=facets(P[ip])
    for xc in PX:
        zc=ZC(xc); f=np.nonzero((abs(np.hypot(X[:,:,0]-xc,X[:,:,2]-zc)-RH)<.05).all(1))[0]; oo=np.nonzero((abs(np.hypot(Xp[:,:,0]-xc,Xp[:,:,2]-zc)-RH)<.05).all(1))[0]; ot=cKDTree(Xp[oo].mean(1)); x=np.einsum('ql,flk->fqk',tq,X[f]).reshape(-1,3); r=np.c_[x[:,0]-xc,0*x[:,0],x[:,2]-zc]; r/=np.linalg.norm(r,axis=1)[:,None]; xp=x.copy(); xp[:,[0,2]]=np.array([xc,zc])+r[:,[0,2]]*(RH-.02)
        _,ii=ot.query(xp,k=12); best=np.full(len(xp),-9.); bf=np.zeros(len(xp),int); bl=np.zeros((len(xp),3))
        for c in range(12):
            Y=Xp[oo][ii[:,c]]; e1,e2=Y[:,1]-Y[:,0],Y[:,2]-Y[:,0]; nn=np.cross(e1,e2); w=xp-Y[:,0]; N2=(nn**2).sum(1); b=(np.cross(w,e2)*nn).sum(1)/N2; c_=(np.cross(e1,w)*nn).sum(1)/N2; l=np.c_[1-b-c_,b,c_]; mm=l.min(1); k=mm>best+1e-9; best[k]=mm[k]; bf[k]=ii[k,c]; bl[k]=l[k]
        bl=np.clip(bl,0,1); bl/=bl.sum(1)[:,None]; ST.append(rows(nb,P[nb]['F'][oo][bf],N6(bl))-rows(ip,np.repeat(P[ip]['F'][f],3,0),np.tile(N6(tq),(len(f),1)))); NT.append(r); AT.append(np.repeat(A[f]/3,3)); XT.append(x); BT.append(np.full(len(x),ip))
S=sp.vstack(ST).tocsr(); N=np.concatenate(NT); AA=np.concatenate(AT); XX=np.concatenate(XT); BB=np.concatenate(BT); m=len(N); Sn=sp.csr_matrix((N.ravel(),(np.repeat(np.arange(m),3),np.arange(3*m))),(m,3*m))@S; kn=2e4; x1=P[nb]['x']; T=56.; f=np.zeros(nd)
for xc,q in zip(PX,(1,-1)):
    for s in(1,-1): k=np.nonzero((np.hypot(x1[:,0]-xc,x1[:,2]-ZC(xc))<4.1)&(x1[:,1]*s>YA)&(x1[:,1]*s<YB))[0]; f[off[nb]+3*k+2]=s*q*T*1e3/(PX[1]-PX[0])/len(k)
F_tw=f; F_tb=np.zeros(nd); x0=P[0]['x']; e=np.nonzero(axr(x0)[0]>axr(x0)[0].max()-.05)[0]; zz=x0[e,2]-x0[e,2].mean(); F_tb[3*e]=51e3*zz/(zz**2).sum()
for xc,q in zip(PX,(-1,1)):
    for sd in(1,-1): k=np.nonzero((np.hypot(x1[:,0]-xc,x1[:,2]-ZC(xc))<4.1)&(x1[:,1]*sd>YA)&(x1[:,1]*sd<YB))[0]; F_tb[off[nb]+3*k+2]=q*51e3/(PX[1]-PX[0])/2/len(k)
GV=np.full(m,GCF)
for ip in range(nb): GV[(BB==ip)&isal(ip,XX)]=GA
r0=np.concatenate([p['x'] for p in P]); print('  tail rest',[round(float(F_tb[c::3].sum()),1) for c in range(3)],'My',round(float((r0[:,2]*F_tb[0::3]-r0[:,0]*F_tb[2::3]).sum())))
for LN,f in (('TWIST 56',F_tw),):
    print('  ==',LN,flush=True)
    on=np.ones(m,bool)
    for it in range(30):
        K=(KB+sp.triu((Sn.T@sp.diags(np.where(on,AA*kn,1e-6))@Sn).tocsr())).tocsr(); K.sort_indices(); l=PyPardisoSolver(mtype=2,size_limit_storage=0); u=np.ravel(l.solve(K,f+Sn.T@(np.where(on,AA*kn,0)*GV))); l.free_memory(everything=True); d=Sn@u-GV; o2=d>0; c=int((o2!=on).sum()); on=o2
        if c<=m//400: break
    cf=AA*kn*np.maximum(d,0); say('it',it,'changes',c,'wall N (body, pin, +y/-y)',[[[round(float(cf[(BB==ip)&(abs(XX[:,0]-xc)<8)&(XX[:,1]*s>0)]@N[(BB==ip)&(abs(XX[:,0]-xc)<8)&(XX[:,1]*s>0)][:,2])) for s in(1,-1)] for xc in PX] for ip in range(nb)])
    # 층마다 몫과 평균 눌림
    for ip in range(nb):
        _,rr,_=axr(XX); a=isal(ip,XX)
        if a.any(): print('   al bearing mean MPa (F / d t)',[round(float(abs((cf[(BB==ip)&a&(abs(XX[:,0]-xc)<8)&(XX[:,1]>0)]@N[(BB==ip)&a&(abs(XX[:,0]-xc)<8)&(XX[:,1]>0)][:,2]))/(2*RH*sum(r1-r0 for r0,r1,_a,_b,mm in RAD[ip] if mm=='al')))) for xc in PX],'share of wall N',[round(float(cf[(BB==ip)&a&(abs(XX[:,0]-xc)<8)].sum()/cf[(abs(XX[:,0]-xc)<8)].sum()),2) for xc in PX])
    for ip in range(nb):
        p=P[ip]; x=[];Sg=[];V=[];VM=[]
        for c0 in range(0,len(p['T']),3000):
            ch=slice(c0,c0+3000); X_,v,dl=grads(p,ch); xm=X_.mean(1); CT=Dm(ip,xm); ue=u[off[ip]+(p['T'][ch][:,:,None]*3+np.arange(3)).reshape(-1,30)]; s=np.einsum('ejk,ekl,el->ej',CT,Bq(dl,np.full(4,.25)),ue,optimize=True); M=s[:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3); _,rr,r=axr(xm); er=r/rr[:,None]; et=np.cross(np.broadcast_to(U,er.shape),er); R=np.stack([np.broadcast_to(U,er.shape),et,er],1); L=np.einsum('eij,ejk,elk->eil',R,M,R); x.append(xm); Sg.append(np.c_[L[:,0,0],L[:,1,1],L[:,2,2],L[:,0,1],L[:,1,2],L[:,0,2]]); V.append(v)
        x=np.concatenate(x); Sg=np.concatenate(Sg); V=np.concatenate(V); ial=isal(ip,x); RR=axr(x)[1]
        for mat,sel in(('cfrp',~ial),('al',ial)):
            if not sel.any(): continue
            y,G,W=x[sel],Sg[sel],V[sel]; t=cKDTree(y)
            for nm,xc,zc,r in(('front pin',PX[0],ZC(PX[0]),RH),('root hole',286,73,7.4),('rear pin',PX[1],ZC(PX[1]),RH)):
                k=np.nonzero(np.hypot(y[:,0]-xc,y[:,2]-zc)<r+3)[0]; O=[]
                lab=(('hoop+',G[:,1]),('hoop-',-G[:,1]),('axial+',G[:,0]),('axial-',-G[:,0]),('shear',abs(G[:,3]))) if mat=='cfrp' else (('vm',None),)
                for n_,a in lab:
                    b=0
                    key=a if a is not None else np.sqrt(((G[:,0]-G[:,1])**2+(G[:,1]-G[:,2])**2+(G[:,2]-G[:,0])**2)/2+3*(G[:,3]**2+G[:,4]**2+G[:,5]**2))
                    for i in k[np.argsort(-key[k])[:300]]:
                        j=t.query_ball_point(y[i],1.,p=np.inf)
                        if W[j].sum()<(2.5 if mat=='cfrp' else 1.2): continue
                        if a is not None: b=max(b,float((a[j]*W[j]).sum()/W[j].sum()))
                        else: q=(G[j]*W[j][:,None]).sum(0)/W[j].sum(); b=max(b,float(np.sqrt(((q[0]-q[1])**2+(q[1]-q[2])**2+(q[2]-q[0])**2)/2+3*(q[3]**2+q[4]**2+q[5]**2))))
                    O.append(f'{n_} {b:.0f} (cell {key[k].max():.0f})')
                rr=np.hypot(y[:,0]-xc,y[:,2]-zc)-r; an=np.degrees(np.arctan2(y[:,2]-zc,y[:,0]-xc))//15; h=np.zeros(2)
                for sd in(1,-1):
                    for a0 in np.unique(an):
                        j=(rr<1)&(an==a0)&(y[:,1]*sd>5)
                        if W[j].sum()>=1: mm=(G[j]*W[j][:,None]).sum(0)/W[j].sum(); h=np.maximum(h,[mm[1],abs(mm[3])])
                print('   ',ip,mat,nm,'box2:',' | '.join(O),'| wall 1mm avg hoop/shear',h.round(0).tolist(),flush=True)
    p=P[nb]; X_,v,dl=grads(p,slice(None)); D=Dm(nb,X_.mean(1)); s=np.einsum('ejk,ekl,el->ej',D,Bq(dl,np.full(4,.25)),u[off[nb]+(p['T'][:,:,None]*3+np.arange(3)).reshape(-1,30)],optimize=True); xm=X_.mean(1); xc=np.array(PX)[abs(xm[:,[0]]-np.array(PX)).argmin(1)]; core=np.hypot(xm[:,0]-xc,xm[:,2]-ZC(xc))<3.98
    print('    pin bending cell max',round(float(abs(s[core,1]).max())),'collar',round(float(abs(s[~core,1]).max())) if RC else '-','turn deg',round(float(np.degrees((u[off[nb]+2::3][(abs(x1[:,0]-PX[0])<4.1)&(x1[:,1]>30)].mean()-u[off[nb]+2::3][(abs(x1[:,0]-PX[1])<4.1)&(x1[:,1]>30)].mean())/(PX[1]-PX[0])*2)),2),'END',flush=True)
