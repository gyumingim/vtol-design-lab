"""worst.py <이름> <pk> x,y,z [x,y,z ..] : 자리 (3 mm 안) 의 가장 낮은 한 점, 거기서 0.5 / 1 / 2 mm 떨어진 겉면 값, 어느 살인지. 반지름 1 mm 평균 (판정값) 과 평균 안 한 값"""
import sys,pickle,numpy as np,trimesh; sys.stdout.reconfigure(encoding='utf8'); sys.path.insert(0,'wg/tools')
import fea_surf as F, fea_core as C
n,pk=sys.argv[1:3]; D=pickle.load(open(f'work/fld_{n}.pkl','rb')); K=pickle.load(open(f'work/{pk}.pkl','rb')); T={a:trimesh.Trimesh(*K[a],process=False) for a in('wing','hub','glue')}
def cd(t,p):
    q=t.triangles; q=q[(q.min(1)<p+4).all(1)&(q.max(1)>p-4).all(1)]
    return float(np.linalg.norm(trimesh.triangles.closest_point(q,np.repeat(p[None],len(q),0))-p,axis=1).min()) if len(q) else 9.
for (k,S),c in zip(D['F'],D['names']):
    P,N,W=D['P'][k],D['N'][k],D['W'][k]; S=S.astype(float); tr=C.cKDTree(P); w=W/np.clip(6*W,.02,1) if len(D['P'])>=6e5 else W
    for q in sys.argv[3:]:
        q=np.array([float(v) for v in q.split(',')]); I=np.array(tr.query_ball_point(q,5.5)); A=np.empty((len(I),)+S.shape[1:]); sw=np.empty(len(I))
        for j,i in enumerate(I): J=np.array(tr.query_ball_point(P[i],1.)); J=J[N[J]@N[i]>.9]; A[j]=np.tensordot(w[J]/w[J].sum(),S[J],1); sw[j]=W[J].sum()
        f=lambda x:[l/np.maximum(v.max(1),1e-6) for v,l in zip(F.meas(x,(0,1.,0)),(C.S_IN,C.S_LAY,C.S_LAY))]
        a,b=f(A),f(S[I]); m=np.min(a,0); r=np.min(b,0); z=np.where((np.linalg.norm(P[I]-q,axis=1)<3)&(sw>=.02),m,99); j=int(z.argmin()); p=P[I[j]]; d=np.linalg.norm(P[I]-p,axis=1)
        o={a_:cd(t,p) for a_,t in T.items()}
        print(f'{n} {c}\n 자리 {q.tolist()} -> 가장 낮은 점 {p.round(2).tolist()} 면방향 {N[I[j]].round(2).tolist()} 살 {min(o,key=o.get)} (거리 '+', '.join(f'{a_} {v:.2f}' for a_,v in o.items())+')')
        print('  그 점: 평균 층안 %.2f 층사이 %.2f 전단포함 %.2f | 평균 안 한 값 %.2f | 문턱 1.7 밑 넓이 %.2f mm2 (5.5 mm 안)'%(*[x[j] for x in a],r[j],W[I][m<1.7].sum()))
        for R in(.5,1.,2.,3.):
            g=np.abs(d-R)<.2; print('  %.1f mm 떨어진 겉면 %d 점: 가장 낮은 %.2f 가운데값 %.2f (평균 안 한 값 가장 낮은 %.2f)'%(R,g.sum(),m[g].min(),np.median(m[g]),r[g].min()) if g.any() else f'  {R} 점 없음')
