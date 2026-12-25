"""날개 뿌리 클램프 단단함이 떨림 (고유 진동수) 에 주는 영향 (12-25): 보 모델 + 몸통 옆벽 무름 + 밀기 자리 (선형, 닿아 있을 때). python tools/root_vib.py"""
import sys; sys.argv=['x','6']; import numpy as np, pickle, fea_body as B, root_contact as RC, fea_global as FG; from scipy.linalg import eigh
B.D['names']=FG.names(); g=B.grid(6.); PT=RC.patches(g,B.G,B.P['CP']); A=pickle.load(open(B.C.WORK/'flex6.pkl','rb')); f=RC.beam(); X=f.X; n=6*len(X); f.build()
M=np.zeros((n,n)); inv=B.D['masses']; tot=0
for q,r,m in inv:
    i=6*f.key[q]; r=np.asarray(r,float)-X[f.key[q]]; S=np.array([[0,-r[2],r[1]],[r[2],0,-r[0]],[-r[1],r[0],0]]); T=np.hstack([np.eye(3),-S]); m=m/1000 if m>20 else m; M[i:i+6,i:i+6]+=m*T.T@T; tot+=m
M+=np.diag(np.tile([1e-7]*3+[1e-2]*3,len(X))); print('kg',tot)
near=lambda x:min((k for k in f.key if k[0]=='f'),key=lambda k:abs(k[1]-x)); H=np.zeros((len(PT),n))
for j,(nm,s,d,_,x) in enumerate(PT):
    a,b=near(x[0]),('w',s*80)
    if nm=='클램프': a,b=('f',266),('pin',s); x=np.array([266.,x[1],X[f.key[b]][2]])
    for nd,sg in((b,1),(a,-1)): i=6*f.key[nd]; r=x-X[f.key[nd]]; H[j,i+1]+=sg*d; H[j,i+3:i+6]+=sg*d*np.cross(r,[0,1.,0])
cl=np.array([p[0]=='클램프' for p in PT]); K0=f.K if isinstance(f.K,np.ndarray) else f.K.toarray(); near_=np.array([p[0]=='클램프' or p[4][0]<266 for p in PT])
def run(nm,on,kj):
    C=A[np.ix_(on,on)]+np.diag(cl[on]/kj); K=K0+H[on].T@np.linalg.solve(C,H[on]); w,v=eigh((K+K.T)/2*1000,M); fr=np.sqrt(np.clip(w,0,None))/2/np.pi; print(nm,[round(float(x),1) for x in fr[:22] if x>.5][:12]); return v
c=np.where(cl)[0]
for kj in (60.,410.,3000.): run(f'뿌리 앞쪽 판 닿음 + 스프링 {kj:.0f}',np.where(near_)[0],kj)
run('판 모두 떨어짐 (가장 나쁨), 스프링 60만',c,60.)
