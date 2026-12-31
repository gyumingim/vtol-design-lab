"""앞 모터 받침 B4 전체를 입체 풀이.  python b4_fe.py 만들기 이름 칸 cad 부품파일 | 3mf 판   -> out/_b4_이름.npz     python b4_fe.py 풀기 이름 [하중 번호 ...] -> out/b4_fe.json
하중 = 프롭 자리 (x -108) 를 손으로 118 N (위, 아래, 양옆, 앞으로 당김, 뒤로 밀기) 과 비행 (추력 38 N, 모터 돌림 1.0 N·m, 자이로 0.9 N·m, 돌풍 3.71 g 의 모터 무게). 돌림과 자이로는 어림한 값
전달 = 모터 나사 M3 넷만 (모터 면이 판에 닿아 받쳐 주는 것은 안 셈: 나쁜 쪽). 당김은 판 뒤 머리 자리 고리, 누름은 판 앞 나사 둘레 고리, 옆 힘과 돌림은 구멍 벽. 고정 = 옆판 나사 8개의 인서트 구멍 벽 (옆판에 붙이지 않음)
평균 = 반지름 1 mm 공 (기준 1.8), 한 칸 = 0.6 mm 안팎 (기준 1.2). 세기 가정: 당김 20, 층 사이 11.4 MPa (층은 x 로 쌓임). 재 본 적 없음"""
import sys, json, time, datetime, hashlib, numpy as np; from body_lib import *; from scipy import ndimage as nd; from scipy.signal import fftconvolve as fc
P_ = json.load(open(HERE/'params.json', encoding='utf8'))['nose']; X0, TP = P_['motor_x'], P_['plate_t']; ZT = IF['nose']['thrust_z']; RB = 12.5/2**.5; YK = IF['keel']['y']-IF['keel']['t']/2; HO = [h for h in IF['keel']['holes'] if h['k'].startswith('코')]
def make(nm, h, how, src, core=None):      # D [x, y, z] = 비행기 좌표의 채움 비율
    if how == 'cad':
        m = load(src) if not src.endswith('.npz') else (lambda d: Manifold(m3.Mesh64(d['v'].astype(float), d['f'].astype(np.uint64))))(np.load(src)); from matplotlib.path import Path
        b = np.array(m.bounding_box()); lo = b[:3]-h; N = np.ceil((b[3:]+h-lo)/h).astype(int); D = np.zeros(N, np.float32); t = m.transform(np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, 0]])); s = (np.arange(4)+.5)/4*h
        Y, Z = [(lo[i]+np.arange(N[i])[:, None]*h+s).ravel() for i in (1, 2)]; G_ = np.stack(np.meshgrid(Y, Z, indexing='ij'), -1).reshape(-1, 2)
        for i in range(N[0]):
            a = np.zeros(len(G_), int)
            for p in t.slice(float(lo[0]+(i+.5)*h)).to_polygons(): p = np.array(p); sg = np.sign(np.sum(p[:, 0]*np.roll(p[:, 1], -1)-np.roll(p[:, 0], -1)*p[:, 1])); a += (sg*Path(np.vstack([p, p[:1]]), closed=True).contains_points(G_)).astype(int)
            D[i] = (a > 0).reshape(N[1], 4, N[2], 4).mean((1, 3))
        if core is not None: dp = nd.distance_transform_edt(D > .5)*h; X_ = lo[0]+(np.arange(N[0])+.5)*h; D[(dp > 1.9) & (X_ > core)[:, None, None]] *= .4      # 벽 1.9 안쪽은 자이로이드 40 % (x > core 에서만)
        sha = 'CAD (속을 꽉 채운 것으로 봄)'; g = m.volume()*RHO
    else:
        import gcode_vox as G, slice_all as SA; D, lo, _ = G.vox(src, 'B4', h); R = np.array(SA.posem('B4'))[:3, :3]; assert (R == np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])).all(); D = D.transpose(2, 0, 1); lo = np.array([lo[2], lo[0], lo[1]]); sha = hashlib.sha256((HERE/f'3mf/{src}.3mf').read_bytes()).hexdigest(); g = load('B4').volume()*RHO
    np.savez_compressed(OUT/f'_b4_{nm}.npz', D=D.astype(np.float32), lo=lo, h=h, sha=sha); print(nm, D.shape, '찬 칸', int((D > .02).sum()), '채움 g', round(float(D.sum())*h**3*RHO, 1), 'CAD g', round(g, 1), flush=True)
A_ = 108.+X0      # 프롭에서 판 앞면까지 57
CS = [('손 118 N 위', (0, 0, 118), (0, 118*A_, 0)), ('손 118 N 아래', (0, 0, -118), (0, -118*A_, 0)), ('손 118 N 오른쪽', (0, 118, 0), (0, 0, -118*A_)), ('손 118 N 왼쪽', (0, -118, 0), (0, 0, 118*A_)), ('손 118 N 앞으로 당김', (-118, 0, 0), (0, 0, 0)), ('손 118 N 뒤로 밀기', (118, 0, 0), (0, 0, 0)),
      ('비행: 추력, 돌풍 무게 아래, 돌림, 자이로 위아래', (-38, 0, -10), (1000, -10*21.5-900, 0)), ('비행: 추력, 돌풍 무게 아래, 돌림, 자이로 옆', (-38, 0, -10), (1000, -10*21.5, 900)), ('비행: 추력, 돌풍 무게 위, 돌림 반대, 자이로', (-38, 0, 10), (-1000, 10*21.5+900, 0)),
      ('테두리 118 N 위 (참고: 모터 면이 축에서 13 mm 떨어진 곳을 누른다고 볼 때)', (0, 0, 118), (0, 118*A_, 0)), ('테두리 118 N 아래 (참고)', (0, 0, -118), (0, -118*A_, 0))]      # 힘 N, 판 앞면 가운데에서의 모멘트 N·mm (앞 = -x)
def solve(nm, pick):
    import neck_fe as N_; Z_ = np.load(OUT/f'_b4_{nm}.npz'); D, lo, h = np.minimum(Z_['D'], 1.), Z_['lo'], float(Z_['h']); N_.q = h; K_, CB = N_.Ke(); S = D > .06; L, _ = nd.label(S); S = L == np.bincount(L.ravel())[1:].argmax()+1; I = np.argwhere(S); E = D[S].astype(float); P = lo+(I+.5)*h; t0 = time.time()
    N = np.array(S.shape)+1; cor = np.array([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]); un, el = np.unique((I[:, None]+cor)@np.array([N[1]*N[2], N[2], 1]), return_inverse=True); el = el.reshape(-1, 8).astype(np.int32); nn = len(un); dof = (3*el[:, :, None]+np.arange(3, dtype=np.int32)).reshape(-1, 24)
    fx = np.any([(np.hypot(P[:, 0]-q['x'], P[:, 2]-q['z']) < 2.+1.1*h) & (np.abs(P[:, 1]) > YK-7.) for q in HO], 0); fr = np.ones(3*nn); fr[dof[fx].ravel()] = 0; dg = np.bincount(dof.ravel(), np.outer(E, np.diag(K_)).ravel(), 3*nn)
    A = lambda u: np.bincount(dof.ravel(), ((u[dof]@K_)*E[:, None]).ravel(), 3*nn)*fr; SC = [(a*RB, ZT+b*RB) for a in (1, -1) for b in (1, -1)]; print(nm, '칸', len(I), '고정', int(fx.sum()), flush=True)
    G = lambda v: (lambda a: (a.__setitem__(S, v), a)[1])(np.zeros(S.shape)); m = int(np.ceil(1/h)); ball = (sum(a**2 for a in np.meshgrid(*[np.arange(-m, m+1)*h]*3, indexing='ij')) <= 1.0001).astype(float); cub = np.ones((3, 3, 3)) if h < .35 else np.ones((1, 1, 1)); far = nd.distance_transform_edt(~G(1.*fx).astype(bool))[S]*h > 1.2; RES = []
    def add(f, k, F_): g_ = el[k].ravel(); w = np.repeat(E[k], 8); w = w/w.sum(); [np.add.at(f, 3*g_+j, F_[j]*w) for j in range(3)]
    for ic in pick or range(len(CS)):
        say, F_, M_ = CS[ic]; f = np.zeros(3*nn); T_ = []; M_ = (M_[0], M_[1]+TP/2*F_[2], M_[2]-TP/2*F_[1])      # 옆 힘은 구멍 벽 (판 두께 가운데) 에 걸므로 그 팔만큼 보탬
        for y, z in SC:      # 나사 넷의 힘 (중심에서 y, z-ZT)
            dz = z-ZT; s2 = 4*RB**2; T_x = F_[0]/4+(M_[1]*dz-M_[2]*y)/s2; T_y, T_z = F_[1]/4-M_[0]*dz/(2*s2), F_[2]/4+M_[0]*y/(2*s2); T_x = T_x if say[:3] != '테두리' else -abs(M_[1])/2/(RB+13) if T_x < 0 else 0.; r = np.hypot(P[:, 1]-y, P[:, 2]-z); ring = (r > 1.7) & (r < 2.75)
            if T_x: add(f, ring & ((P[:, 0] > X0+TP-1.1*h) & (P[:, 0] < X0+TP) if T_x < 0 else P[:, 0] < X0+1.1*h), (T_x, 0, 0))
            d = np.array([T_y, T_z]); n_ = np.linalg.norm(d)
            if n_ > .1: wl = (r < 1.7+1.2*h) & (P[:, 0] < X0+TP) & (((P[:, 1]-y)*d[0]+(P[:, 2]-z)*d[1])/np.maximum(r, .1) > .3*n_); add(f, wl, (0, T_y, T_z))
            T_.append(round(T_x))
        if say[:3] == '테두리': sd = np.sign(M_[1]); add(f, (P[:, 0] < X0+1.1*h) & (np.abs(P[:, 1]) < 4) & (np.abs(P[:, 2]-ZT-13*sd) < 1.5), (abs(M_[1])/(RB+13), 0, 0))
        g_ = f.reshape(-1, 3); X = lo+np.stack([un//(N[1]*N[2]), un//N[2] % N[1], un % N[2]], 1)*h-[X0, 0, ZT]; mo = np.cross(X, g_).sum(0); f *= fr; u = np.zeros(3*nn); R = f.copy(); z = R/dg; p = z.copy(); rz = R@z
        for it in range(20000):
            Ap = A(p); a = rz/(p@Ap); u += a*p; R -= a*Ap
            if np.linalg.norm(R) < 2e-5*np.linalg.norm(f): break
            z = R/dg; rn = R@z; p = z+rn/rz*p; rz = rn
        sg = u[dof]@CB.T; r = {}
        for t, k in (('평균', ball), ('한칸', cub)):
            w = np.maximum(fc(G(E), k, 'same'), 1e-3)[S]; q = np.stack([fc(G(E*sg[:, j]), k, 'same')[S]/w for j in range(6)], 1); T = np.zeros((len(q), 3, 3)); T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = q[:, :3].T; T[:, 0, 1] = T[:, 1, 0] = q[:, 3]; T[:, 1, 2] = T[:, 2, 1] = q[:, 4]; T[:, 0, 2] = T[:, 2, 0] = q[:, 5]; s = np.stack([np.linalg.eigvalsh(T)[:, 2]/20, q[:, 0]/11.4], 1)*far[:, None]; o = np.argsort(-s.max(1)); pk = []
            for i in o[:40000]:
                if all(np.linalg.norm(P[i]-P[j]) > 6 for j in pk): pk.append(i)
                if len(pk) == 3: break
            r[t] = [(round(float(1/s[i].max()), 2), ('당김', '층 사이')[int(s[i].argmax())], P[i].round(1).tolist()) for i in pk]
        RES.append(dict(하중=say, **r, 나사_앞뒤힘=T_, 합모멘트=mo.round(0).tolist(), 처짐_mm=round(float(np.linalg.norm(u.reshape(-1, 3), axis=1).max()/2300), 3), 번=it)); print(RES[-1], f'{time.time()-t0:.0f}s', flush=True)
        J_ = OUT/'b4_fe.json'; J = json.load(open(J_, encoding='utf8')) if J_.exists() else {}; J[nm] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 칸=h, sha=str(Z_['sha']), 칸수=len(I), rows=RES); json.dump(J, open(J_, 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1)
if __name__ == '__main__':
    if sys.argv[1] == '여럿': k = sys.argv.index('/'); [solve(n, [int(v) for v in sys.argv[k+1:]]) for n in sys.argv[2:k]]; sys.exit()
    make(sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5], float(sys.argv[6]) if len(sys.argv) > 6 else None) if sys.argv[1] == '만들기' else solve(sys.argv[2], [int(v) for v in sys.argv[3:]])
