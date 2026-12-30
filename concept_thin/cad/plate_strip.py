"""앞 창 밑 띠의 판 안쪽 휨 (평면 응력): 앞 안장 볼트가 M3 구멍 x 34, 106 을 266 N 씩 아래로 당길 때. python runjob.py 15 plate_strip.py [옛 iface.json]
판만 셈 (배터리 받침, 껍질, 발 밑면은 안 도움). 두 가지 붙잡음: 뒤 x > 130 만 / 뒤와 코 받침 둘레 x < -8 도. 등방 E 60 GPa 로 봄 (모양 값에는 거의 영향 없음)."""
import sys,pathlib
S=open(pathlib.Path(__file__).with_name('plate_win.py'),encoding='utf8').read(); src=S[:S.index('def run(')]; __file__=str(pathlib.Path(__file__).with_name('plate_win.py')); exec(src)
now=K; R={}
def solve(nm,both,h=.8,P=266.,t=2.,E=60e3,nu=.3):
    X,T,H=mesh(False,14.4,h); p=X[T]; A=.5*((p[:,1,0]-p[:,0,0])*(p[:,2,1]-p[:,0,1])-(p[:,2,0]-p[:,0,0])*(p[:,1,1]-p[:,0,1])); T[A<0]=T[A<0][:,[0,2,1]]; p=X[T]; A=abs(A)
    b=p[:,[1,2,0],1]-p[:,[2,0,1],1]; d=p[:,[2,0,1],0]-p[:,[1,2,0],0]; B=np.zeros((len(T),3,6)); B[:,0,::2]=b; B[:,1,1::2]=d; B[:,2,::2]=d; B[:,2,1::2]=b; B/=2*A[:,None,None]
    D=E/(1-nu*nu)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); Ke=np.einsum('eia,ij,ejb,e->eab',B,D,B,A*t); q=np.stack([2*T,2*T+1],2).reshape(len(T),6); n=2*len(X); G=sp.coo_matrix((Ke.ravel(),(np.repeat(q,6,1).ravel(),np.tile(q,(1,6)).ravel())),(n,n)).tocsr(); f=np.zeros(n)
    for x,z in ((34,54.),(106,56.3)):
        i=np.where(abs(np.hypot(X[:,0]-x,X[:,1]-z)-1.7)<.03)[0]; w=np.clip(-(X[i,1]-z)/1.7,0,None)**2; f[2*i+1]-=P*w/w.sum()
    m=X[:,0]>130
    if both: m|=X[:,0]<-8
    fr=np.setdiff1d(np.arange(n),np.r_[2*np.where(m)[0],2*np.where(m)[0]+1]); u=np.zeros(n); u[fr]=sl.spsolve(G[fr][:,fr].tocsc(),f[fr]); S=np.einsum('ij,ejk,ek->ei',D,B,u[q]); W=np.zeros(len(X)); N=np.zeros((len(X),3)); [np.add.at(W,T[:,k],A) for k in range(3)]; [np.add.at(N,T[:,k],S*A[:,None]) for k in range(3)]; N/=W[:,None]; v=np.abs((N[:,0]+N[:,1])/2)+np.hypot((N[:,0]-N[:,1])/2,N[:,2]); r=[]
    for k,c in (('창 아래 모서리와 띠',(X[:,0]>5)&(X[:,0]<128)&(X[:,1]<76)&(np.hypot(X[:,0]-34,X[:,1]-54)>3.2)&(np.hypot(X[:,0]-106,X[:,1]-56.3)>3.2)),('M3 구멍 가장자리',np.minimum(np.hypot(X[:,0]-34,X[:,1]-54),np.hypot(X[:,0]-106,X[:,1]-56.3))<3.2),('창 위',(X[:,0]>5)&(X[:,0]<128)&(X[:,1]>=76))): i=np.where(c)[0]; j=i[v[i].argmax()]; r.append((k,round(float(v[j])),X[j].round(1).tolist()))
    print(nm,'뒤와 코' if both else '뒤만',len(T),r,'처짐 mm',round(float(abs(u[1::2]).max()),2),flush=True)
for nm,k in [('지금',now)]+([('옛',json.load(open(sys.argv[1],encoding='utf8'))['keel'])] if len(sys.argv)>1 else []):
    K=k; [solve(nm,b) for b in (True,False)]
