"""quick block solver: python bv.py spec.npz  (npz: M int8 materials, R density, lo, h, plus json meta). materials 1 PLA 2 screw 3 tube(steel/al) 4 bracket metal 5 fill
y-up = -Y model axes kept world: arrays indexed x,y,z in world mm"""
import sys,json,time,numpy as np,scipy.sparse as sp
from scipy.ndimage import correlate1d as c1
def box2(a,h,L=2.):
    w=L/h; r=max(0,int(np.ceil((w-1)/2-1e-3))); k=np.clip((w+1)/2-np.abs(np.arange(-r,r+1)),0,1.); k/=k.sum()
    for ax in range(3): a=c1(a,k,axis=ax,mode='constant')
    return a
d=np.load(sys.argv[1],allow_pickle=True); M=d['M'].astype(int); R=d['R'].astype(float); lo=d['lo']; h=float(d['h']); J=json.loads(str(d['meta'])); FN=J.get('F',510.)

for a in sys.argv[2:]: k_,v_=a.split('='); J[k_]=json.loads(v_)
if J.get('fillgap'):      # epoxy between crown and plate edge (E 2700 x 1.1), bonded to the plate; to the foot only when glue=1
    c_=0
    for i,j in np.ndindex(M.shape[:2]):
        z=M[i,j]; t5=np.flatnonzero(z==5)
        if len(t5) and t5[0]>0:
            b4=np.flatnonzero(z[:t5[0]]==4)
            if len(b4) and (z[b4[-1]+1:t5[0]]==0).all(): R[i,j,b4[-1]+1:t5[0]]=1.1; c_+=t5[0]-b4[-1]-1; z[b4[-1]+1:t5[0]]=1
    print('gap filled, cells',c_)
S=J['screws']; n=np.array(M.shape); N1=n+1; NT=int(np.prod(N1))
nu=.35; gp=np.array([-1,1])/np.sqrt(3); cn=np.array([[a,b,c] for a in (0,1) for b in (0,1) for c in (0,1)]); sg=2*cn-1; D=np.zeros((6,6)); mu=1/(2*(1+nu)); D[:3,:3]=nu/((1+nu)*(1-2*nu)); D[range(3),range(3)]+=2*mu; D[range(3,6),range(3,6)]=mu
def Bm(x):
    B=np.zeros((6,24))
    for a in range(8):
        s=sg[a]; q=1+s*x; X,Y,Z=np.array([s[0]*q[1]*q[2],s[1]*q[0]*q[2],s[2]*q[0]*q[1]])/8*2/h; B[:,3*a:3*a+3]=[[X,0,0],[0,Y,0],[0,0,Z],[Y,X,0],[0,Z,Y],[Z,0,X]]
    return B
Ke=sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in ((a,b,c) for a in gp for b in gp for c in gp))*(h/2)**3
el=np.argwhere(M>0); mt=M[tuple(el.T)]; rho=R[tuple(el.T)]; EM=J['E']; E=np.array([0,2700.,EM['screw'],EM['tube'],EM['br'],EM.get('fill',2700.)])[mt]; E=np.where(mt==1,2700*rho,E)
GL=J.get('glue',0); body=np.array([0,0,1,1,0 if GL else 2,0])[mt]   # PLA+fill 0, screw+tube 1, bracket 2
nid=lambda q:(q[...,0]*N1[1]+q[...,1])*N1[2]+q[...,2]
un,con=np.unique(nid(el[:,None]+cn[None])+NT*body[:,None],return_inverse=True); con=con.reshape(-1,8); nn=len(un); ug=un%NT; bo=un//NT; q=np.stack([ug//(N1[1]*N1[2]),ug//N1[2]%N1[1],ug%N1[2]],-1)*h+lo; ce=lo+h*(el+.5)
ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24); iu=np.triu_indices(24); K0=sp.csr_matrix((3*nn,3*nn)); 
for a in range(0,len(el),20000):
    e_=ed[a:a+20000]; k_=Ke[iu][None]*E[a:a+20000,None]; i,j=e_[:,iu[0]],e_[:,iu[1]]; K0=K0+sp.coo_matrix((k_.ravel(),(np.minimum(i,j).ravel(),np.maximum(i,j).ravel())),(3*nn,3*nn)).tocsr()
# mean element centre around each node, for outward normals
cc=np.zeros((nn,3)); ct=np.zeros(nn)
for a in range(8): np.add.at(cc,con[:,a],ce); np.add.at(ct,con[:,a],1)
cc=cc/ct[:,None]
A_,B_,nr=[],[],[]; head=[]; who=[]
def pairs(b1,b2):
    a=np.flatnonzero(bo==b1); t=un[a]-b1*NT+b2*NT; p=np.minimum(np.searchsorted(un,t),nn-1); ok=un[p]==t; return a[ok],p[ok]
SW={0:[],}
a,b=pairs(1,0); nr0=np.zeros((len(a),3)); wh=np.full(len(a),-1); hd=np.zeros(len(a),bool)
a2,b2=pairs(1,2)
def scr(a):
    v=np.zeros((len(a),3)); w=np.full(len(a),-1); hh=np.zeros(len(a),bool)
    for j,s in enumerate(S):
        r=q[a][:,[0,2]]-[s['x'],s['z']]; dd=np.hypot(*r.T); ni=(np.abs(q[a][:,1]-s.get('yn',J.get('headin',-99)))<.4*h)&(dd>s['r']+.4)&(dd<4.); k=dd<s['ro']+1.2; k&=dd<4.; w[k]=j; t=k&(np.abs(q[a][:,1]-s['ys'])<.8*h)&(dd>s['r']+.4); hh|=t; t2=ni; hh|=t2; w[t2]=j; v[t2]=[0,1,0]; u=k&~t&~t2; v[u,0]=r[u,0]/np.maximum(dd[u],.1); v[u,2]=r[u,1]/np.maximum(dd[u],.1); v[t]=[0,-1,0]
    return v,w,hh
v1,w1,h1=scr(a); v2,w2,h2=scr(a2)
a3,b3=pairs(2,0); v3=cc[b3]-cc[a3]; v3/=np.maximum(np.linalg.norm(v3,axis=1),1e-9)[:,None]
CA=np.r_[a,a2,a3]; CB=np.r_[b,b2,b3]; NR=np.r_[v1,v2,v3]; WH=np.r_[w1,w2,np.full(len(a3),-1)]; HD=np.r_[h1,h2,np.zeros(len(a3),bool)]; KI=np.r_[np.zeros(len(a)),np.ones(len(a2)),np.full(len(a3),2)]
YF=np.interp(q[:,0],J['yf'][0],J['yf'][1]) ; core=np.zeros(nn,bool)
for s in S: core|=(bo==1)&(np.hypot(q[:,0]-s['x'],q[:,2]-s['z'])<(s['ro']+.3 if J.get('tubefix',1) else s['r']+.3))
fix=core&(q[:,1]<YF+.6*h)
if 'fixb' in J:      # metal pieces with the carbon modelled: only the listed boxes are held
    fix=np.zeros(nn,bool)
    for b_,x0,x1,y0,y1,z0,z1 in J['fixb']: fix|=(bo==b_)&(q[:,0]>x0)&(q[:,0]<x1)&(q[:,1]>y0)&(q[:,1]<y1)&(q[:,2]>z0)&(q[:,2]<z1)
fz=np.zeros(3*nn,bool)
for b_,x0,x1,y0,y1,z0,z1 in J.get('fixz',[]): fz[2::3]|=(bo==b_)&(q[:,0]>x0)&(q[:,0]<x1)&(q[:,1]>y0)&(q[:,1]<y1)&(q[:,2]>z0)&(q[:,2]<z1)
face=np.flatnonzero(~fix&(q[:,1]<YF+.2+.6*h)&(q[:,0]<J['face_x1'])); fr=np.flatnonzero(~np.repeat(fix,3)&~fz)
kn=2700*h*20.; m1=len(CA); m2=len(face); ri=np.r_[np.repeat(np.arange(m1),6),m1+np.arange(m2)]; ci=np.r_[np.c_[3*CA,3*CA+1,3*CA+2,3*CB,3*CB+1,3*CB+2].ravel(),3*face+1]; vi=np.r_[np.c_[NR,-NR].ravel(),-np.ones(m2)]; C=sp.csr_matrix((vi,(ri,ci)),(m1+m2,3*nn))
KF=(K0+sp.triu(K0,1).T+sp.diags(np.full(3*nn,1e-3))).tocsr(); del K0; print('el',len(el),'nodes',nn,'contacts',m1,m2,flush=True)
def nut(b_):
    if b_.get('tap'): r_=b_.get('r',2.); dd=np.hypot(q[:,0]-b_['x'],q[:,1]-b_.get('y',41.)); return np.flatnonzero((bo==(0 if GL else 2))&(dd>r_-.3)&(dd<r_+.6)&(q[:,2]<b_['zn'])&((q[:,0]-b_['x'])*J.get('side',0)>=0))
    if b_.get('ins'): k=(mt==5)&(np.abs(ce[:,0]-b_['x'])<5); return np.unique(con[k])
    x,z0=b_['x'],b_['zn']; dd=np.hypot(q[:,0]-x,q[:,1]-41.); bb=2 if b_.get('br') else 0; g=np.flatnonzero((bo==bb)&(np.abs(q[:,2]-z0)<.75*h)&(dd>2.1)&(dd<3.7)); return g
xs=[b_['x'] for b_ in J['bolts']]; O={}; notst=bo!=1; low=[]
key=np.round(q[:,[0,1]]/h).astype(int); o_=np.lexsort((q[:,2],key[:,1],key[:,0])); o_=o_[notst[o_]]; kk=key[o_]; low=o_[np.r_[True,(np.diff(kk,axis=0)!=0).any(1)]]
if J.get('single') and not J.get('cs'): xs=xs*2; J['bolts']=J['bolts']*2
CS=[('both',[0,1],None),('rear pulls, front pushed up',[1],0),('front pulls, rear pushed up',[0],1)][:J.get('cases',3)]
if J.get('single'): CS=[('pull',[0],None),('push up',[],0)]
if J.get('cs'): CS=[(c[0],c[1],c[2]) for c in J['cs']]; FM=[c[3] for c in J['cs']]
else: FM=[None]*9
def pr(s): T=np.zeros((len(s),3,3)); 
for nm,wh_,toe in CS:
    f=np.zeros((nn,3))
    fm=FM.pop(0)
    for m_,i in enumerate(wh_): g=nut(J['bolts'][i]); assert len(g)>4,len(g); f[g,2]-=(fm[m_] if fm else FN)/len(g)
    if toe=='up': g=np.concatenate([nut(b_) for b_ in J['bolts']]); f[g,2]+=fm/len(g); toe=None
    if toe=='off': xb_=J['bolts'][0]['x']; zb_=q[bo==0][:,2].min() if GL else q[bo==2][:,2].min(); g=np.flatnonzero((bo==(0 if GL else 2))&(np.abs(q[:,2]-zb_)<.1*h)&(q[:,0]-xb_>4.4)&(q[:,0]-xb_<11.6)); f[g,2]+=fm/len(g); print('off push at',q[g].mean(0).round(1),len(g)); toe=None
    if toe is not None:
        x=xs[toe]; mid=(xs[0]+xs[1])/2; g=low[(np.abs(q[low,0]-x)<8) if J.get('toe','near')=='near' else ((q[low,0]-xs[1-toe])*(x-xs[1-toe])>abs(xs[1]-xs[0])**2)]; f[g,2]+=FN/len(g)
    on=np.ones(m1+m2,bool); t0=time.time()
    for it in range(25):
        k=np.where(on,kn,1e-6*kn)
        if J.get('pd'):
            from pypardiso import PyPardisoSolver
            A=sp.triu((KF+(C.T@sp.diags(k)@C)).tocsr()[fr][:,fr]).tocsr(); A.sort_indices(); so=PyPardisoSolver(mtype=2,size_limit_storage=0); u=np.zeros(3*nn); u[fr]=np.ravel(so.solve(A,f.ravel()[fr])); so.free_memory(everything=True); del A
        else:
            A=(KF+(C.T@sp.diags(k)@C)).tocsr()[fr][:,fr].tocsr(); dg=1/A.diagonal(); bb=f.ravel()[fr]; x=np.zeros(len(fr)) if it==0 else x; rr=bb-A@x; z=dg*rr; p=z.copy(); rz=rr@z; nb=np.linalg.norm(bb); ni=0; tol=(1e-3 if it<3 else 1e-4)
            while np.linalg.norm(rr)>tol*nb and ni<20000: Ap=A@p; al=rz/(p@Ap); x+=al*p; rr-=al*Ap; z=dg*rr; r2=rr@z; p=z+(r2/rz)*p; rz=r2; ni+=1
            u=np.zeros(3*nn); u[fr]=x;
        w=C@u; o2=w>0; ch=int((o2!=on).sum()); on=o2
        if (it>=3 or J.get('pd')) and ch<=5: break
    U=u.reshape(-1,3); P_=np.where(on,w*kn,0.); Fc=P_[:m1,None]*NR; r=dict(it=it,ch=ch,t=round(time.time()-t0)); br={}; tot={}
    for j,s in enumerate(S):
        k=(WH==j)&~HD&(KI==0); y_=q[CA][k,1]; F_=Fc[k]; b_=0; ly=np.unique(np.round(y_,3))
        for y0 in np.arange(s['y0'],s['ys']-1.9,.25):
            w_=(y_>=y0-.01)&(y_<y0+2.01)
            if w_.any(): b_=max(b_,float(np.hypot(*F_[w_][:,[0,2]].sum(0)))/(2*(2*s['ro'] if y0+1<s['y0']+s['tl'] else 2*s['r'])))
        br[s['x']]=round(20/max(b_,1e-6),2); tot[s['x']]=[*F_[:,[0,2]].sum(0).round().tolist(),'head',round(float(P_[:m1][(WH==j)&HD].sum())),'onbracket',Fc[(WH==j)&(KI==1)][:,[0,2]].sum(0).round().tolist()]
    r['bear_SF']=br; r['scr']=tot; r['plateface']=round(float(P_[m1:].sum()))
    s_=((u[ed]@(D@Bm(np.zeros(3))).T)*E[:,None]); pl=(mt==1)|(mt==5); ix=tuple(el[pl].T); wr=np.zeros(tuple(n)); wr[ix]=np.where(mt[pl]==5,1,rho[pl]); wm=np.maximum(box2(wr,h),1e-9); real=mt[pl]==1; cp=ce[pl]
    av=np.stack([(lambda z:(z.__setitem__(ix,s_[pl][:,j]),box2(z,h)/wm)[1][ix])(np.zeros(tuple(n))) for j in range(6)],1); ce_=s_[pl]/np.maximum(wr[ix],.05)[:,None]; full=wr[ix]>.5
    PR=lambda s:np.linalg.eigvalsh(s[:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3))
    def top(v,l,nmx=3):
        v=np.where(real,v,0); o=[]
        for i in np.argsort(-v)[:4000]:
            if all(np.linalg.norm(cp[i]-c)>7 for _,c in o): o.append((round(l/max(v[i],1e-9),2),cp[i].round(1)))
            if len(o)>=nmx: break
        return [(a,b.tolist()) for a,b in o]
    r['pull2']=top(PR(av)[:,2],20.); r['layer2']=top(av[:,1],11.4,2); r['lshear2']=top(np.hypot(av[:,3],av[:,4]),11.4,2); r['cell']=top(np.where(full,PR(ce_)[:,2],0),20.); r['cell_layer']=top(np.where(full,np.maximum(ce_[:,1],np.hypot(ce_[:,3],ce_[:,4])),0),11.4,2)
    for a_,m_ in (('carbon',5),('bracket',4),('tube',3),('screw',2)):
        k=mt==m_
        if k.any(): t=s_[k]; vm=np.sqrt(((t[:,0]-t[:,1])**2+(t[:,1]-t[:,2])**2+(t[:,2]-t[:,0])**2)/2+3*(t[:,3:]**2).sum(1)); i=vm.argmax(); r[a_+'_vM']=(round(float(vm[i])),ce[k][i].round(1).tolist())
    if GL:      # glue between leg and plate: foot cells whose -y neighbour is carbon, means over 5x5 mm (x,z) and 2x2
        G=np.zeros(tuple(n),int); G[tuple(el.T)]=np.arange(len(el))+1; me=np.zeros(tuple(n),int); me[tuple(el.T)]=mt; k=np.argwhere((me[:,1:]==4)&(me[:,:-1]==5)); id_=G[k[:,0],k[:,1]+1,k[:,2]]-1; ss=s_[id_]; ff=np.zeros((n[0],n[2],4)); ff[k[:,0],k[:,2]]=np.c_[np.ones(len(k)),ss[:,1],ss[:,3],ss[:,4]]
        for w_ in (5.,2.):
            m_=int(round(w_/h)); a_=ff
            for ax in (0,1): c_=np.cumsum(np.insert(a_,0,0,axis=ax),axis=ax); a_=np.take(c_,range(m_,c_.shape[ax]),ax)-np.take(c_,range(0,c_.shape[ax]-m_),ax)
            ok=a_[...,0]>.99*m_*m_; r[f'glue{w_:g}']=(round(float((np.hypot(a_[...,2],a_[...,3])/m_**2)[ok].max()),2),'pull',round(float((a_[...,1]/m_**2)[ok].max()),2),'area',round(len(k)*h*h)) if ok.any() else None
    r['onmetal']={s['x']:[np.round(Fc[(WH==j)&(KI==1)&~HD].sum(0)).tolist(),'heads',round(float(P_[:m1][(WH==j)&HD].sum()))] for j,s in enumerate(S)}; r['toplate']=[round(float(P_[:m1][KI==2].sum())),(P_[:m1][KI==2]@q[CA][KI==2]/max(P_[:m1][KI==2].sum(),1e-9)).round(1).tolist()]
    r['fixz_N']=[round(float((KF[3*np.flatnonzero(fz[2::3])+2]@u).sum())),round(float((KF[3*np.flatnonzero(fix)+2]@u).sum()))]; r['move']=round(float(np.abs(U[bo==0]).max()),3); O[nm]=r; print('==',nm); [print('   ',k,v) for k,v in r.items()]; sys.stdout.flush()
B={}
for r in O.values():
    for k in ('pull2','layer2','lshear2','cell','cell_layer'): B[k]=min(B.get(k,99),r[k][0][0])
    B['bear']=min(B.get('bear',99),*r['bear_SF'].values())
print('SUM',sys.argv[1],J.get('note',''),B,flush=True)
