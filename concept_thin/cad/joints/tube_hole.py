"""꼬리관 가로 구멍 (뒤 핀 x 310, 날개 뒤 핀 x 286) 입체 풀이. 관 세 겹 (28/26 + 덧관 26/24 + 속관 24/22) 을 붙은 벽 3 mm 로 봄. 반쪽 (y > 0), 구멍은 y 방향으로 뚫림, 휨은 길이 내내 같음 (나쁜 쪽).
python tube_hole.py d2=10 n=1 [d1=15]  ->  out/tube_hole_<d2>_<n>.json. 가정: 고른 직교 이방 벽, 덧관 터진 줄 무시, 빈 구멍 (핀이 받쳐 주는 것 안 셈), 카본 길이 방향 200 MPa"""
import sys, json, datetime, pathlib, itertools, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
H = pathlib.Path(__file__).resolve().parent; kv = dict(q.split('=') for q in sys.argv[1:]); d2, d1, n = float(kv.get('d2', 10)), float(kv.get('d1', 15)), float(kv.get('n', 1)); RI, RO = 11., float(kv.get('ro', 14)); RM = (RI+RO)/2; DZ = float(kv.get('dz', -2.6)); NT = int(kv.get("nt", max(2, round((RO-RI)*n))))      # ro=15: 겉 덧관 30/28 까지 붙은 벽 4 mm
def cells():      # 네모마다 (매개 격자 -> x, s, 구멍가 가중치 w, 구멍 z) 를 만듦
    m, k = 2*round(10*n), round(16*n); B = 12.; Bs = 17.; out = []; g = lambda a, b, c: np.linspace(a, b, c+1)
    for xc, d, dz in ((286., d1, DZ), (310., d2, 0.)):
        r = np.concatenate([[0], np.cumsum(1.13**(np.arange(k)/n))]); r /= r[-1]; e = g(-B, B, m); es = g(-Bs, Bs, m)
        per = np.r_[np.c_[e[:-1], np.full(m, -Bs)], np.c_[np.full(m, B), es[:-1]], np.c_[-e[:-1], np.full(m, Bs)], np.c_[np.full(m, -B), -es[:-1]]]; per = np.r_[per, per[:1]]; a = np.arctan2(per[:, 1]*B/Bs, per[:, 0]); hx, hz = xc+d/2*np.cos(a), dz+d/2*np.sin(a)
        X = hx[None]*(1-r[:, None])+(xc+per[:, 0])[None]*r[:, None]; out.append((X, hz[None]*np.ones_like(X), per[:, 1][None]*np.ones_like(X), r[:, None]*np.ones_like(X)))
    S = RM*np.pi/2; so = [g(-S, -Bs, max(2, round(3*n))), g(-Bs, Bs, m), g(Bs, S, max(2, round(3*n)))]; xe = [g(250, 274, round(10*n)), g(274, 298, m), g(298, 322, m), g(322, 346, round(10*n))]
    for i, xs in enumerate(xe):
        for j, ss in enumerate(so):
            if i in (1, 2) and j == 1: continue
            X, S_ = np.meshgrid(xs, ss, indexing='ij'); out.append((X, S_*0, S_, np.ones_like(X)))
    return out
P, E = [], []; t = np.linspace(RI, RO, NT+1); c0 = 0
for X, hz, s, w in cells():
    a, b = X.shape; V = np.empty((a, b, NT+1, 3))
    for q, r in enumerate(t): th = np.arcsin(np.clip(hz/r, -1, 1))*(1-w)+s/RM*w; V[:, :, q] = np.stack([X, r*np.cos(th), r*np.sin(th)], -1)
    I = c0+np.arange(a*b*(NT+1)).reshape(a, b, NT+1); c0 += I.size; P.append(V.reshape(-1, 3)); E.append(np.stack([I[i:a-1+i, j:b-1+j, k:NT+k] for i, j, k in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))], -1).reshape(-1, 8))
P, E = np.concatenate(P), np.concatenate(E); _, i0, inv = np.unique(np.round(P, 5)+0., axis=0, return_index=True, return_inverse=True); P, E = P[i0], inv.ravel()[E]; N = len(P)
sg = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)
def dN(q): f = 1+sg*q; return np.stack([sg[:, 0]*f[:, 1]*f[:, 2], sg[:, 1]*f[:, 0]*f[:, 2], sg[:, 2]*f[:, 0]*f[:, 1]], 0)/8      # (3, 8)
def Bm(G):      # G (e, k, 3) -> (e, 6, 3k): xx yy zz yz xz xy
    e, k = G.shape[:2]; B = np.zeros((e, 6, 3*k)); x, y, z = G[..., 0], G[..., 1], G[..., 2]
    B[:, 0, 0::3] = x; B[:, 1, 1::3] = y; B[:, 2, 2::3] = z; B[:, 3, 1::3] = z; B[:, 3, 2::3] = y; B[:, 4, 0::3] = z; B[:, 4, 2::3] = x; B[:, 5, 0::3] = y; B[:, 5, 1::3] = x; return B
jac = lambda q: np.einsum('ak,ekb->eab', dN(q), XE); grad = lambda q, J: np.einsum('eba,ak->ekb', np.linalg.inv(J).transpose(0, 1, 2), dN(q))      # dN/dx_b = inv(J)[b,a] dN_a
XE = P[E]; J0 = jac(np.zeros(3)); neg = np.linalg.det(J0) < 0; E[neg] = E[neg][:, [4, 5, 6, 7, 0, 1, 2, 3]]; XE = P[E]; J0 = jac(np.zeros(3)); d0 = np.linalg.det(J0); assert (d0 > 0).all(); i00 = np.linalg.inv(J0)
bub = lambda q, dj: Bm((i00*(-2*q)[None, None]).transpose(0, 2, 1)*(d0/dj)[:, None, None])
def Cm(Ex, Ey, G, c, s):      # 축: x 길이, r 반지름, th 둘레 -> 전체 좌표 (요소마다)
    nu = .3; Gt = G if Ex == Ey else min(G, 4.); S = np.zeros((6, 6)); S[0, 0], S[1, 1], S[2, 2] = 1/Ex, 1/Ey, 1/Ey; S[0, 1] = S[1, 0] = S[0, 2] = S[2, 0] = -nu/Ex; S[1, 2] = S[2, 1] = -(.3 if Ex == Ey else .35)/Ey; S[3, 3], S[4, 4], S[5, 5] = 1/Gt, 1/G, 1/Gt; C = np.linalg.inv(S)*1e3
    T = np.zeros((len(c), 6, 6)); T[:, 0, 0] = 1; T[:, 1, 1] = c*c; T[:, 1, 2] = s*s; T[:, 1, 3] = c*s; T[:, 2, 1] = s*s; T[:, 2, 2] = c*c; T[:, 2, 3] = -c*s; T[:, 3, 1] = -2*c*s; T[:, 3, 2] = 2*c*s; T[:, 3, 3] = c*c-s*s; T[:, 4, 4] = c; T[:, 4, 5] = -s; T[:, 5, 4] = s; T[:, 5, 5] = c; return np.einsum('eji,jk,ekl->eil', T, C, T)
cen = XE.mean(1); th = np.arctan2(cen[:, 2], cen[:, 1]); g_ = 1/3**.5; Q = [np.array(q)*g_ for q in itertools.product((-1, 1), repeat=3)]; I_ = np.pi/64*((2*RO)**4-22**4)
def solve(Ex, Ey, G):
    C = Cm(Ex, Ey, G, np.cos(th), np.sin(th)); Ku = np.zeros((len(E), 24, 24)); Ka = np.zeros((len(E), 24, 9)); Kb = np.zeros((len(E), 9, 9))
    for q in Q:      # Wilson 부드러운 요소 (휨에 굳지 않게)
        J = jac(q); dj = np.linalg.det(J); assert (dj > 0).all(); B = Bm(grad(q, J)); A = bub(q, dj); CB = C@B*dj[:, None, None]; CA = C@A*dj[:, None, None]; Ku += B.transpose(0, 2, 1)@CB; Ka += B.transpose(0, 2, 1)@CA; Kb += A.transpose(0, 2, 1)@CA
    R_ = -np.linalg.inv(Kb)@Ka.transpose(0, 2, 1); K = Ku+Ka@R_; D = (E[:, :, None]*3+np.arange(3)).reshape(-1, 24); K = sp.coo_matrix((K.ravel(), (np.repeat(D, 24, 1).ravel(), np.tile(D, (1, 24)).ravel())), (3*N, 3*N)).tocsr(); K.sum_duplicates(); del Ku, Ka, Kb; out = {}
    y0 = np.nonzero(P[:, 1] < 1e-6)[0]; j = lambda x, z: int(np.argmin(np.linalg.norm(P-[x, 0, z], axis=1)))
    for nm, ax, fix in (('side', 1, (0, 2)), ('vert', 2, (1,))):      # 1 N·m: 양 끝 당김 = M y / I
        f = np.zeros(3*N)
        for x_, sgn in ((346., 1), (250., -1)):
            for F_ in ([1, 2, 6, 5], [0, 3, 7, 4], [0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [3, 2, 6, 7]):
                k = np.abs(P[E[:, F_], 0]-x_).max(1) < 1e-6
                if not k.any(): continue
                q = E[k][:, F_]; p = P[q]; ar = np.linalg.norm(np.cross(p[:, 2]-p[:, 0], p[:, 3]-p[:, 1]), axis=1)/2
                for a_, b_ in itertools.product((-g_, g_), repeat=2):
                    Nq = np.array([(1-a_)*(1-b_), (1+a_)*(1-b_), (1+a_)*(1+b_), (1-a_)*(1+b_)])/4; yy = p[:, :, ax]@Nq
                    for i in range(4): np.add.at(f, 3*q[:, i], sgn*1e3*yy/I_*ar/4*Nq[i])
        bc = np.concatenate([3*y0+a for a in fix]+[[3*j(250, -RO)+1, 3*j(346, -RO)+1] if nm == 'side' else [3*j(250, -RO)+2, 3*j(346, -RO)+2, 3*j(250, RO)]])
        fr = np.setdiff1d(np.arange(3*N), bc); u = np.zeros(3*N); A_ = K[fr][:, fr].tocsr()
        if 'cg' in kv: d_ = sp.diags(1/A_.diagonal()); u[fr], ok_ = sl.cg(A_, f[fr], rtol=1e-8, maxiter=60000, M=d_); assert ok_ == 0, ok_      # 메모리 아낌
        else: lu = sl.splu(A_.tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0., options=dict(SymmetricMode=True)); u[fr] = lu.solve(f[fr]); del lu
        del A_
        ue = u[D]; al = np.einsum('eij,ej->ei', R_, ue); Z = np.zeros(N); W = np.zeros(N)
        for i, q in enumerate(sg): J = jac(q); dj = np.linalg.det(J); v = np.einsum('ei,ei->e', C[:, 0], np.einsum('eij,ej->ei', Bm(grad(q, J)), ue)+np.einsum('eij,ej->ei', bub(q, dj), al)); np.add.at(Z, E[:, i], v); np.add.at(W, E[:, i], 1)      # 마디로 끌어낸 길이 방향 응력, 마디 평균
        out[nm] = Z/W
    return out
if __name__ == '__main__':
    rows = []; near = {x: np.abs(np.hypot(P[:, 0]-x, P[:, 2]-z)-d/2) < 1e-3 for x, d, z in ((286., d1, DZ), (310., d2, 0.))}; xs = np.unique(P[:, 0].round(4)); far = np.abs(P[:, 0]-xs[1]) < 1e-3; full = kv.get('mat'); print('dof', 3*N, '구멍가 마디', {k: int(v.sum()) for k, v in near.items()}, '14 mm 자리 이름 응력 (1 N·m)', round(RO*1e3/I_, 3), flush=True)
    for Ex, Ey, G in ([(90, 12, 5)] if full == 'mid' else [(70, 70, 70/2.6)] if full == 'iso' else [(90, 12, 5), *itertools.product((70, 120), (8, 20), (4, 6))]):
        s = solve(Ex, Ey, G); o = dict(Ex=Ex, Ey=Ey, G=G, far_side=round(float(np.abs(s['side'][far]).max()/(RO*1e3/I_)), 3), far_vert=round(float(np.abs(s['vert'][far]).max()/(RO*1e3/I_)), 3))
        for x, k in near.items():
            for c, a, b in (('옆 1', 1, 0), ('위 1', 0, 1), ('위 51 + 옆 2.7', 2.7, 51), ('위 51 - 옆 2.7', -2.7, 51)): v = a*s['side'][k]+b*s['vert'][k]; o[f'x{x:g} {c}'] = round(float(np.abs(v).max()), 3)
        rows.append(o); print(o, flush=True)
    (H/f'out/tube_hole_{d2:g}_{d1:g}_{n:g}{full or ""}{f"_ro{RO:g}" if RO > 14.5 else ""}{f"_dz{DZ:g}" if DZ != -2.6 else ""}{f"_nt{NT}" if "nt" in kv else ""}{"_cg" if "cg" in kv else ""}.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), args=sys.argv[1:], dof=3*N, nominal_14=round(RO*1e3/I_, 3), rows=rows), ensure_ascii=False, indent=1), encoding='utf8')
