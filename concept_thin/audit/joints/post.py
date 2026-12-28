import numpy as np,sys,glob,os; from scipy.spatial import cKDTree
# bond patches lying (>=80 % of nominal area) on ONE face; mag = area mean of |t|, net = |vector mean|, peel only outward normal + shear
def patch(P,A,T,N,fid,tag,scale=1.):
    n=(T*N).sum(1); sh=np.linalg.norm(T-n[:,None]*N,axis=1); s=np.linalg.norm(T,axis=1); Tm=np.maximum(n,0); e=np.hypot(sh,Tm); o=[]
    for A0 in(5.6,25,64,88):
        R=(A0/np.pi)**.5; b=[0,0,0]; at=None
        for f in np.unique(fid):
            q=np.nonzero(fid==f)[0]; K=cKDTree(P[q])
            for j in q[np.argsort(-s[q])[:2500]]:
                k=q[K.query_ball_point(P[j],R)]; a=A[k].sum()
                if a<.8*A0: continue
                v=(s[k]*A[k]).sum()/a
                if v>b[0]: b[0]=v; at=P[j].round(0).tolist()
                b[1]=max(b[1],np.linalg.norm((T[k]*A[k][:,None]).sum(0))/a); b[2]=max(b[2],(e[k]*A[k]).sum()/a)
        o.append(f'{A0:g}mm2 SF |t| {2.5/max(b[0],1e-9)/scale:.2f} shear+peel-tension {2.5/max(b[2],1e-9)/scale:.2f} net {2.5/max(b[1],1e-9)/scale:.2f} @{at}')
    print(tag,'area',round(A.sum()),'mean',round((s*A).sum()/A.sum(),2),'peak',round(s.max(),1),'|',' | '.join(o),flush=True)
for f in sorted(glob.glob(sys.argv[1])):
    z=np.load(f); t=os.path.basename(f)
    if 't45' in f:
        k=z['Pt'][:,2]<111.95; patch(z['Pt'],z['At'],z['Tt'],z['Nt'],np.zeros(len(z['At'])),t+' tube'); patch(z['Pc'],z['Ac'],z['Tc'],np.tile([1.,0,0],(len(z['Ac']),1)),(z['Pc'][:,0]>29).astype(int),t+' cheek')
    else: patch(z['P'],z['A'],z['T'],z['N'],z['P'][:,0].round(1) if 'plate' in f else np.zeros(len(z['A'])),t)
