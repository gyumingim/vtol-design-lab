"""Auditor's own FE of saddle block on the REAL extruded walls. python fe8.py F|R h [nofill] [nosleeve]"""
import sys,json,numpy as np,scipy.sparse.linalg as sl,time
from geo3 import *; from scipy.ndimage import label,correlate1d
c,h=sys.argv[1],float(sys.argv[2]); FILL='nofill' not in sys.argv; SLV='nosleeve' not in sys.argv
P=json.load(open(B+'params.json',encoding='utf8')); BO=P['legs']['bolt']; YP=32.5; YB=41.; LB=266.
z=zipfile.ZipFile(B+'3mf/10_블록.3mf'); M_,C_,I_=objs(z); _,L,_g=gcode(z); ms=z.read('Metadata/model_settings.config').decode(); si=z.read('Metadata/slice_info.config').decode(); nm='B8'+c
idn={y:int(x) for x,y in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"',si)}
oid=next(m[1] for m in re.finditer(r'<object id="(\d+)">(.*?)</object>',ms,re.S) if re.search(r'key="name" value="([^"]*)"',m[2])[1]==nm); p,cc,tr_=C_[oid][0]; v,q=M_[(p,cc)]; TC=np.array((tr_ or '1 0 0 0 1 0 0 0 1 0 0 0').split(),float).reshape(4,3); v=v@TC[:3]+TC[3]; T=I_[oid]; print('component transform',tr_)
d=np.load(B+f'out/{nm}.npz')['v']; pos=np.c_[d[:,0],-d[:,2],d[:,1]] if c=='F' else np.c_[d[:,0],d[:,2],-d[:,1]]; off=np.array([*(pos.min(0)+pos.max(0))[:2]/2,pos[:,2].min()]); vc=np.array([*(v.min(0)+v.max(0))[:2]/2,v[:,2].min()])
S=np.array([l[:6] for l in L if l[6]==idn[nm] and l[7]!='Brim']); W=v@T[:3]+T[3]; gx=np.r_[S[:,0],S[:,2]]; gy=np.r_[S[:,1],S[:,3]]; sh=np.array([(gx.min()+gx.max())/2-(W[:,0].min()+W[:,0].max())/2,(gy.min()+gy.max())/2-(W[:,1].min()+W[:,1].max())/2]); print('gcode shift vs mesh',sh.round(2),'g',round(S[:,5].sum()*1.24e-3,2))
Ri=np.linalg.inv(T[:3]); lay=.2
def back(P3): q=(P3-T[3])@Ri-vc+off; return np.c_[q[:,0],q[:,2],-q[:,1]] if c=='F' else np.c_[q[:,0],-q[:,2],q[:,1]]     # -> airplane x,y,z
n0=np.maximum(1,np.ceil(np.hypot(S[:,2]-S[:,0],S[:,3]-S[:,1])/(h/4)).astype(int)); r=np.repeat(np.arange(len(S)),n0); t=(np.arange(len(r))-np.repeat(np.cumsum(n0)-n0,n0)+.5)/n0[r]; a=S[:,:2]-sh; b=S[:,2:4]-sh; ln=np.maximum(np.hypot(*(b-a).T),1e-6); w=np.clip(S[:,5]/ln/lay,.2,.9); no=np.c_[-(b-a)[:,1],(b-a)[:,0]]/ln[:,None]
lo=d.min(0)-2*h; n=np.ceil((d.max(0)+2*h-lo)/h).astype(int); D=np.zeros(n)
for o in(-.4,-.2,0,.2,.4):
  for dz in(-.05,-.15):
    p3=np.c_[a[r]+(b-a)[r]*t[:,None]+no[r]*(o*w[r])[:,None],S[r,4]+dz]; j=np.floor((back(p3)-lo)/h).astype(int); ok=((j>=0)&(j<n)).all(1); np.add.at(D,tuple(j[ok].T),(S[r,5]/n0[r]/10)[ok])
D/=h**3; _o=((back(np.c_[(a+b)/2,S[:,4]-.1])<d.min(0)-.3)|(back(np.c_[(a+b)/2,S[:,4]-.1])>d.max(0)+.3)).any(1); print('g outside part box',round(S[_o,5].sum()*1.24e-3,3)); print('vol check',round(D.sum()*h**3*1.24e-3,2),'max',D.max().round(2)); D=np.minimum(D,1); D[D<.08]=0
g=[lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]; X,Y,Z=np.meshgrid(*g,indexing='ij')
bolts=[34.,106.] if c=='F' else [272.,344.]
if FILL:
    for xb in bolts: tt=BO['seat'][f'{xb:g}']+20; k=(abs(X-xb)<3.6)&(Y>YB-4.16)&(Y<49.4)&(Z>tt-3.4)&(Z<tt)&(np.hypot(X-xb,Y-YB)>2.25); D[k]=1
SC=[(34,54,46.9),(106,56.3,46.9),(70,54,46.9)] if c=='F' else [(272,69,44.5),(300,73,47.),(320,71.6,47.),(337,71,49.5)]; bush={34,106,272,337} if SLV else set()
yf=lambda x: YP+(2.2 if c=='R' and x>275.7 else 0)-(.2 if c=='R' and x>275.7 else 0)
for x,zz,ys in SC: ro=np.hypot(X-x,Z-zz); D[(ro<(2.6 if x in bush else 1.7 if x!=337 else 1.7))&(Y<(yf(x)+12 if x in bush else 99))]=0; D[(ro<1.6)]=0; D[(ro<3.3)&(Y>ys)&~((x==337))]=0
lb,_=label(D>0); D[lb!=np.argmax(np.bincount(lb[D>0]))]=0
el=np.argwhere(D>0); rho=D[tuple(el.T)]; E=2700*rho; N=n+1; gid=lambda q:(q[...,0]*N[1]+q[...,1])*N[2]+q[...,2]; cn=np.array([[i,j,k] for i in(0,1) for j in(0,1) for k in(0,1)]); un,con=np.unique(gid(el[:,None]+cn),return_inverse=True); con=con.reshape(-1,8); nn=len(un); q=np.stack([un//(N[1]*N[2]),un//N[2]%N[1],un%N[2]],-1)*h+lo
nu=.35; sg=2*cn-1; la=nu/((1+nu)*(1-2*nu)); mu=1/(2*(1+nu)); Dm=np.zeros((6,6)); Dm[:3,:3]=la; Dm[[0,1,2],[0,1,2]]+=2*mu; Dm[[3,4,5],[3,4,5]]=mu
def Bm(x):
    o=np.zeros((6,24))
    for i in range(8): w_=1+sg[i]*x; dx,dy,dz=np.array([sg[i][0]*w_[1]*w_[2],sg[i][1]*w_[0]*w_[2],sg[i][2]*w_[0]*w_[1]])/8*2/h; o[:,3*i:3*i+3]=[[dx,0,0],[0,dy,0],[0,0,dz],[dy,dx,0],[0,dz,dy],[dz,0,dx]]
    return o
gp=1/np.sqrt(3); Ke=sum(Bm(np.array([i,j,k])*gp).T@Dm@Bm(np.array([i,j,k])*gp) for i in(-1,1) for j in(-1,1) for k in(-1,1))*(h/2)**3; ed=(3*con[:,:,None]+np.arange(3)).reshape(-1,24); edf=ed.ravel(); dg=np.bincount(edf,(E[:,None]*np.diag(Ke)).ravel(),3*nn)
# screws: beams on contact springs. each screw a chain along y, clamped at the plate face, EI steel M3 core 2.5 / + Al sleeve 5/3.2
cnt=np.zeros(nn); np.add.at(cnt,con.ravel(),1); surf=cnt<8
idx=[];nor=[];who=[]
for j,(x,zz,ys) in enumerate(SC):
    ro=np.hypot(q[:,0]-x,q[:,2]-zz); R0=np.where((q[:,1]<yf(x)+12.01) if x in bush else False,2.6,1.7); k=np.flatnonzero(surf&(ro<R0+h*1.01)&(q[:,1]<ys+.01)); idx.append(k); nor.append((q[k][:,[0,2]]-[x,zz])/np.maximum(ro[k],.3)[:,None]); who.append(np.full(len(k),j))
idx,nor,who=map(np.concatenate,(idx,nor,who)); hd=[]; 
for j,(x,zz,ys) in enumerate(SC): ro=np.hypot(q[:,0]-x,q[:,2]-zz); hd.append(np.flatnonzero(surf&(ro<2.9)&(abs(q[:,1]-ys)<.8*h)))
face=np.flatnonzero(surf&(q[:,1]<np.array([yf(x) for x in q[:,0]])+.2+.6*h)); K0=2700*h*10.
lev=[np.unique(q[idx[who==j]][:,1].round(4)) for j in range(len(SC))]
def flex(j):     # screw compliance at levels: cantilever from plate face
    x,zz,ys=SC[j]; y=np.maximum(lev[j]-yf(x),0)+.3; EI=205e3*np.pi/64*2.6**4+(70e3*np.pi/64*(5**4-3.2**4) if x in bush else 0); Yi,Yj=np.meshgrid(y,y,indexing='ij'); m_=np.minimum(Yi,Yj); M_=np.maximum(Yi,Yj); return m_**2*(3*M_-m_)/(6*EI)
FL=[flex(j) for j in range(len(SC))]; row=[np.searchsorted(lev[who[i]],q[idx[i],1].round(4)) for i in range(len(idx))]; row=np.array(row)
# joint unknowns: screw level displacements ux,uz ; stiffness inverse of flexibility
KS=[np.linalg.inv(f+np.eye(len(f))*1e-9) for f in FL]; o0=np.cumsum([0]+[len(l) for l in lev]); ns=o0[-1]; sid=o0[who]+row; NT=3*nn+2*ns
def run(who_,toe,name,extra=None):
    f=np.zeros((nn,3))
    for xb in who_:
        tt=BO['seat'][f'{xb:g}']+16.6; ro=np.hypot(q[:,0]-xb,q[:,1]-YB); k=np.flatnonzero((ro>2.2)&(ro<3.6)&(abs(q[:,2]-tt)<.55*h)); assert len(k)>5; f[k,2]-=LB/len(k)
    if toe is not None:
        k=np.flatnonzero(toe(q[:,0])&surf); key=(q[k,0]/h).round().astype(int)*10000+(q[k,1]/h).round().astype(int); o=np.lexsort((q[k,2],key)); k=k[o][np.r_[True,np.diff(key[o])>0]]; f[k,2]+=LB/len(k)
    act=np.ones(len(idx),bool); af=np.ones(len(face),bool); hdc=np.concatenate(hd) if sum(map(len,hd)) else np.zeros(0,int); ah=np.ones(len(hdc),bool); x=None
    for it in range(20):
        def mul(v_):
            u=v_[:3*nn]; s=v_[3*nn:].reshape(-1,2); y=np.bincount(edf,((u[ed]@Ke)*E[:,None]).ravel(),3*nn).reshape(-1,3); U=u.reshape(-1,3); dn=((s[sid]-U[idx][:,[0,2]])*nor).sum(1)*act*K0; ys_=np.zeros((ns,2))
            for a_,c_ in((0,0),(1,2)): y[:,c_]-=np.bincount(idx,dn*nor[:,a_],nn); ys_[:,a_]=np.bincount(sid,dn*nor[:,a_],ns)
            for j in range(len(SC)): sl_=slice(o0[j],o0[j+1]); ys_[sl_]+=KS[j]@s[sl_]
            y[face,1]+=U[face,1]*af*K0; np.add.at(y,(hdc,1),U[hdc,1]*ah*K0); y+=1e-3*U; return np.r_[y.ravel(),ys_.ravel()]
        dd=np.zeros((nn,3)); np.add.at(dd,(idx,0),nor[:,0]**2*act*K0); np.add.at(dd,(idx,2),nor[:,1]**2*act*K0); dd[face,1]+=af*K0; np.add.at(dd,(hdc,1),ah*K0); ds=np.zeros((ns,2)); [ds.__setitem__(slice(o0[j],o0[j+1]),np.diag(KS[j])[:,None]) for j in range(len(SC))]; np.add.at(ds,sid,nor**2*(act*K0)[:,None]); pre=1/np.r_[(dg+dd.ravel()+1e-3),ds.ravel()]
        x,inf=sl.cg(sl.LinearOperator((NT,)*2,mul,dtype=float),np.r_[f.ravel(),np.zeros(2*ns)],x0=x,rtol=1e-4,maxiter=30000,M=sl.LinearOperator((NT,)*2,lambda v_:pre*v_.ravel(),dtype=float)); assert inf==0
        U=x[:3*nn].reshape(-1,3); s=x[3*nn:].reshape(-1,2); dn=((s[sid]-U[idx][:,[0,2]])*nor).sum(1); a2=dn>0; f2=U[face,1]<0; h2=U[hdc,1]>0; ch=(a2!=act).sum()+(f2!=af).sum()+(h2!=ah).sum(); act,af,ah=a2,f2,h2
        if ch<=max(4,len(idx)//200): break
    F=np.maximum(dn,0)*K0; o={}
    for j,(xs,zz,ys) in enumerate(SC):
        k=who==j; Fj=(F[k][:,None]*nor[k]); tot=np.hypot(*Fj.sum(0)); pk=0
        for y0 in np.arange(yf(xs),ys-1.9,.25): k2=(q[idx[k],1]>=y0-.01)&(q[idx[k],1]<y0+2-.01); dia=5 if(xs in bush and y0+1<yf(xs)+12) else 3; pk=max(pk,np.hypot(*Fj[k2].sum(0))/(dia*2))
        o[f'x{xs}']=(round(tot),round(20/max(pk,.01),2))
    S_=((x[:3*nn][ed]@(Dm@Bm(np.zeros(3))).T)*E[:,None]); ip=tuple(el.T); wl=2/h; rk=int(np.ceil((wl-1)/2-1e-6)); ker=np.clip((wl+1)/2-abs(np.arange(-rk,rk+1)),0,1); ker/=ker.sum()
    def av(A_):
        for j in range(3): A_=correlate1d(A_,ker,axis=j,mode='constant')
        return A_
    wa=np.maximum(av(D),1e-9); SA=np.stack([ (lambda A_:(A_.__setitem__(ip,S_[:,j]),av(A_)/wa)[1][ip])(np.zeros(tuple(n))) for j in range(6)],1); G_=np.stack([X[ip],Y[ip],Z[ip]],1); res={}
    def p1(s_): t_=np.empty((len(s_),3,3)); t_[:,0,0],t_[:,1,1],t_[:,2,2]=s_[:,0],s_[:,1],s_[:,2]; t_[:,0,1]=t_[:,1,0]=s_[:,3]; t_[:,1,2]=t_[:,2,1]=s_[:,4]; t_[:,0,2]=t_[:,2,0]=s_[:,5]; return np.linalg.eigvalsh(t_)[:,2]
    okc=rho>.5
    for l_,s_,mk in(('avg',SA,rho>.1),('cell',S_/rho[:,None],okc)):      # layers stack along y: interlayer = yy, xy, yz
        for a_,v_,lim in(('p1',p1(s_),20.),('inter',s_[:,1],11.4),('ishear',np.hypot(s_[:,3],s_[:,4]),11.4)): v_=np.where(mk,v_,0); i=int(v_.argmax()); res[l_+' '+a_]=(round(lim/v_[i],2),G_[i].round(1).tolist())
    print(nm,h,'fill',FILL,'sleeve',SLV,name,'it',it,'| screw N, bearing SF',o,'|',json.dumps(res),flush=True)
xf,xr=bolts; run(bolts,None,'both pull'); run([xr],lambda x:x<xf,'rear pull+front toe'); run([xf],lambda x:x>xr,'front pull+rear toe')
