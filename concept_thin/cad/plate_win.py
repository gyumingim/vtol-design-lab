"""옆판 전체 (창 모서리와 앞쪽) 의 평면 응력. 뿌리 핀과 안쪽 스파가 위아래로 거꾸로 밂. python runjob.py 15 plate_win.py 판두께 앞덧판합 [뒤덧판합=2] [바깥핀덧판=2.5] ...  (네 수씩 한 벌)
12-27 의 plate3.py 를 지금 iface (핀 z 73, 나사 256, 한 장 안쪽 덧판) 로 옮김. 이음은 무른 용수철 1,000 N/mm"""
import sys,pathlib,json,numpy as np,gmsh,scipy.sparse as sp,scipy.sparse.linalg as sl
from shapely.geometry import Polygon,box,Point
from shapely.ops import unary_union
K=json.load(open(pathlib.Path(__file__).with_name('iface.json'),encoding='utf8'))['keel']
def mesh(ext=False,pd=14.4,h=.45):
    P=Polygon(K['outline']).buffer(0)
    if ext: P=unary_union([P,Polygon([(271.5,62.5),(273.5,60.5),(298.5,60.5),(302.5,64.6),(302.5,70),(271.5,70)])])
    for w in K['windows']: b=box(w['x'][0]+w['r'],w['z'][0]+w['r'],w['x'][1]-w['r'],w['z'][1]-w['r']).buffer(w['r'],16); P=P.difference(b)
    H=[dict(q) for q in K['holes']]; [q.update(d=pd) for q in H if q['k']=='뿌리 핀']
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); g=gmsh.model.geo
    def loop(c,s): p=[g.addPoint(x,z,0,s) for x,z in c]; return g.addCurveLoop([g.addLine(p[i],p[(i+1)%len(p)]) for i in range(len(p))])
    cl=lambda r:list(r.coords)[:-1]; L=[loop(cl(P.exterior.simplify(.02)),2.)]+[loop(cl(r),1.) for r in P.interiors]
    for q in H: n=48 if q['d']>10 else 16; t=np.arange(n)*2*np.pi/n; L.append(loop([(q['x']+q['d']/2*np.cos(a),q['z']+q['d']/2*np.sin(a)) for a in t],h if q['x']>200 else .8))
    g.addPlaneSurface(L); g.synchronize(); gmsh.model.mesh.generate(2); tg,xy,_=gmsh.model.mesh.getNodes(); et,_,en=gmsh.model.mesh.getElements(2); m={t:i for i,t in enumerate(tg)}; T=np.vectorize(m.get)(en[0].reshape(-1,3)); X=xy.reshape(-1,3)[:,:2]; gmsh.finalize(); return X,T,H
def run(nm,F286,F207,tp=2.,fr=4.5,bk=2.,po=2.5,E=60e3,nu=.3,pd=14.4,ks=1000.,h=.45):
    X,T,H=mesh(False,pd,h); c=X[T].mean(1); t=np.full(len(T),tp); m=np.zeros(len(T),bool)
    for w in K['doubler']: m|=(c[:,0]>w['x'][0])&(c[:,0]<w['x'][1])&(c[:,1]>w['z'][0])&(c[:,1]<w['z'][1])
    t+=fr*m+bk*((c[:,0]>232)&(c[:,0]<334))+po*((c[:,0]>276)&(c[:,0]<334)&(c[:,1]>61.5))
    p=X[T]; A=.5*((p[:,1,0]-p[:,0,0])*(p[:,2,1]-p[:,0,1])-(p[:,2,0]-p[:,0,0])*(p[:,1,1]-p[:,0,1])); s=np.sign(A); T[s<0]=T[s<0][:,[0,2,1]]; p=X[T]; A=abs(A)
    b=p[:,[1,2,0],1]-p[:,[2,0,1],1]; d=p[:,[2,0,1],0]-p[:,[1,2,0],0]; B=np.zeros((len(T),3,6)); B[:,0,::2]=b; B[:,1,1::2]=d; B[:,2,::2]=d; B[:,2,1::2]=b; B/=2*A[:,None,None]
    D=E/(1-nu*nu)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); Ke=np.einsum('eia,ij,ejb,e->eab',B,D,B,A*t); q=np.stack([2*T,2*T+1],2).reshape(len(T),6); n=2*len(X); G=sp.coo_matrix((Ke.ravel(),(np.repeat(q,6,1).ravel(),np.tile(q,(1,6)).ravel())),(n,n)).tolil(); f=np.zeros(n)
    def rim(x,z,dd): r=np.hypot(X[:,0]-x,X[:,1]-z); return np.where(abs(r-dd/2)<.03)[0]
    def load(x,z,dd,F):      # 구멍 가장자리 반쪽을 cos 로 누름 (F>0 위로)
        i=rim(x,z,dd); s_=(X[i,1]-z)/(dd/2)*np.sign(F); w=np.clip(s_,0,None); fz=w*s_; fz=fz/fz.sum()*F; f[2*i+1]+=fz; f[2*i]+=fz/np.where(s_>.02,s_,1)*(X[i,0]-x)/(dd/2)*np.sign(F)*np.sign(F)*(s_>.02)*np.sign(F)
    load(286,73,pd,F286); load(207,73.5,20.4,F207); d_=G
    for h in H:
        if (h['x'],) and any(abs(h['x']-a)<1 for a in(34,70,106)): 
            for i in rim(h['x'],h['z'],h['d']): d_[2*i+1,2*i+1]+=ks/16; d_[2*i,2*i]+=ks/160
        if any(abs(h['x']-a)<1 for a in(272,320,300,229,256)):
            for i in rim(h['x'],h['z'],h['d']): d_[2*i+1,2*i+1]+=ks/16; d_[2*i,2*i]+=ks/160
    u=sl.spsolve(d_.tocsc(),f); S=np.einsum('ij,ejk,ek->ei',D,B,u[q]); W=np.zeros(len(X)); N=np.zeros((len(X),3)); [np.add.at(W,T[:,k],A) for k in range(3)]; [np.add.at(N,T[:,k],S*A[:,None]) for k in range(3)]; N/=W[:,None]
    pr=lambda S:np.abs((S[:,0]+S[:,1])/2)+np.hypot((S[:,0]-S[:,1])/2,S[:,2]); v=pr(N); R={}
    for k,m in (('x 212~270',(X[:,0]>219)&(X[:,0]<270)),('스파 구멍 둘레',np.hypot(X[:,0]-207,X[:,1]-73.5)<14),('핀 구멍 둘레',np.hypot(X[:,0]-286,X[:,1]-73)<13),('핀 뒤 x 299~334',(X[:,0]>299)),('창 x 145~200',(X[:,0]>145)&(X[:,0]<197))): i=np.where(m)[0]; j=i[v[i].argmax()]; R[k]=(round(float(v[j])),round(200/float(v[j]),2),X[j].round(1).tolist())
    print('PL',nm,len(T),'반력합',round(float(-f[1::2].sum())),R,flush=True)
V=[float(q) for q in sys.argv[1:]]
for k in range(0,len(V),4):
    a=V[k:k+4]; print('##',a); [run(n,-F,F,*a) for n,F in (('대각 아래 879',879),('대각 위',-879),('한쪽 975',975))]
