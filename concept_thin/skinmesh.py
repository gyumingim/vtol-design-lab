"""geom.py 의 매끈한 겉면 -> skin_data.js (3D 보기). python skinmesh.py [칸 mm]"""
import sys, json, base64, datetime, numpy as np, geom as G, layout as X
def enc(V, T, N): b = lambda a: base64.b64encode(a.tobytes()).decode(); return dict(nv=len(V), nt=len(T), q=.05, v=b(np.round(V/.05).astype('<i2')), n=b(np.round(N*127).astype('i1')), t=b(T.astype('<u4')))
def area(V, T, sel=None): c = np.cross(V[T[:,1]]-V[T[:,0]], V[T[:,2]]-V[T[:,0]]); a = np.linalg.norm(c, axis=1)/2; return a
def inset(p):
    '''그물을 날개 그림보다 안 (+) / 밖 (-) 으로: 가운데는 그물이 겉, 앞전·바깥 끝·뒷전 바깥은 날개 그림이 겉'''
    y = np.abs(p[:,1]); Y = np.linspace(0, 200, 101); A = np.array([G.at(v)[:2] for v in Y]); u = (p[:,0]-np.interp(y, Y, A[:,0]))/np.interp(y, Y, A[:,1]); ss = lambda t: np.clip(t, 0, 1)
    return -.08+.2*np.maximum.reduce([ss((.1-u)/.05), ss((y-150)/12), ss((u-.8)/.08)*ss((y-60)/15)])+ss((u-.88)/.06)*ss((y-58)/14)*.3*(y < 150)
def one(M):
    from scipy.sparse import coo_matrix as S; from scipy.sparse.csgraph import connected_components as cc
    V, T, N = M; l = cc(S((np.ones(2*len(T)), (np.r_[T[:,0], T[:,1]], np.r_[T[:,1], T[:,2]])), (len(V),)*2), False)[1]; b = np.bincount(l).argmax(); u, iv = np.unique(T[l[T[:,0]] == b], return_inverse=True); return V[u], iv.reshape(-1, 3).astype(T.dtype), N[u]      # 가장 큰 덩어리만
def build(h=2.5):
    p = X.P; q = p['hoop']; T = p['tail']; bz = min(q['bar_z'])-20
    C = one(G.mesh(lambda r: G.f_center(r, q, inset, False), (-104, -176, bz-4), (518, 176, 116), h)); K = G.mesh(lambda r: G.f_pod(r, T, .12), (800, -52, 10), (1040, 52, 96), 1.2); H = G.mesh(lambda r: G.f_hub(r, p['boom_y'], .12), (84, 364, 8), (372, 418, 90), h*.7)
    # 뒷전과 등줄기가 만나는 얇은 자리는 촘촘한 그물로 갈아 끼움 (그림용)
    F = G.mesh(lambda r: G.f_center(r, q, inset, False), (350, -84, 50), (414, 84, 86), .6); c = C[0][C[1]]; t = lambda v, a: (v[...,0] > 350+a) & (v[...,0] < 414-a) & (np.abs(v[...,1]) < 84-a) & (v[...,2] > 50+a) & (v[...,2] < 86-a)
    V, T0, N = C; T0 = T0[~t(c, 4).all(1)]; e = F[0][F[1]]; T1 = F[1][t(e, 1.2).all(1)]; C2 = (np.r_[V, F[0]], np.r_[T0, T1+len(V)].astype(T0.dtype), np.r_[N, F[2]]); u, iv = np.unique(C2[1], return_inverse=True); C2 = (C2[0][u], iv.reshape(-1, 3), C2[2][u]); build.solid = C
    return dict(center=C2, pod=K, hub=H)
if __name__ == '__main__':
    import trimesh; R = build(float(sys.argv[1]) if len(sys.argv) > 1 else 2.5); (G.HERE/'skin_data.js').write_text('// skinmesh.py 가 만듦 '+datetime.datetime.now().isoformat(timespec='seconds')+'\nwindow.SKIN='+json.dumps({k: enc(*v) for k, v in R.items()})+';\n', encoding='utf8')
    for n, c in dict(R, center=build.solid).items(): m = trimesh.Trimesh(c[0], c[1]); print(n, len(c[0]), m.is_watertight, round(m.volume), m.body_count)
