"""12-19 허브 힘 검사 (복셀 8절점 유한요소, 선형). python tools/hub_fea.py [치수 json] [격자 mm] [결과 json]
관 -> 허브 힘: 관이 단단하다고 보고 물린 길이에서 선형 분포, 둘레는 cos. 스파 구멍은 고정. 나사는 강철 막대. 날개 접착은 '둘 다' 경우에 안 씀 (나쁜 쪽)."""
import sys, json, pathlib, math, time, numpy as np, scipy.sparse as sp, shapely
from shapely.geometry import Polygon
from scipy.spatial import cKDTree
from scipy.sparse.linalg import cg, LinearOperator
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params
E_, NU, G = 3000.0, 0.35, 9.80665
ONLY = None       # 12-20: 한 경우만 ('둘' 등) -> 넷째 인자
T = 4.644*G       # N, T-Motor 표 P18x6.1 100 % (80 % 는 3.276 -> 응력 x 0.705)
def Ke(h, nu=NU):
    g = [-1/math.sqrt(3), 1/math.sqrt(3)]; c = np.array([[i, j, k] for k in (0, 1) for j in (0, 1) for i in (0, 1)])*2-1
    C = np.zeros((6, 6)); C[:3, :3] = nu; C[[0, 1, 2], [0, 1, 2]] = 1-nu; C[[3, 4, 5], [3, 4, 5]] = (1-2*nu)/2; C /= (1+nu)*(1-2*nu)
    col = lambda v: np.array([[v[0], 0, 0], [0, v[1], 0], [0, 0, v[2]], [0, v[2], v[1]], [v[2], 0, v[0]], [v[1], v[0], 0]])
    def B(s): return np.hstack([col([ci[q]*np.prod([1+ci[r]*s[r] for r in range(3) if r != q])/8*2/h for q in range(3)]) for ci in c])
    K = np.zeros((24, 24)); Kua = np.zeros((24, 9)); Kaa = np.zeros((9, 9))      # 비적합 모드 9개 (굽힘에서 너무 뻣뻣해지지 않게) 를 축약
    for s in np.array(np.meshgrid(g, g, g)).reshape(3, -1).T:
        b = B(s); a = np.hstack([col(np.eye(3)[q]*-2*s[q]*2/h) for q in range(3)]); w = h**3/8; K += b.T@C@b*w; Kua += b.T@C@a*w; Kaa += a.T@C@a*w
    return K-Kua@np.linalg.solve(Kaa, Kua.T), C@B((0, 0, 0))
def run(p, h=1.2):
    D = M.design(p); H = D['hub']; hub = D['block']; Y, BZ, X, Z = p['boomY'], p['boomZ'], p['sparX'], p['sparZ']; L = M.HUB['eng']
    scr = M.add(*[M.cyl((x, H['sy'], H['seat']-1), (x, H['sy'], BZ+9), 3.6) for x in H['screws']])
    bb = np.array(hub.bounding_box()); lo = bb[:3]; n = np.ceil((bb[3:]-lo)/h).astype(int); vox = np.zeros(n, bool); st = np.zeros(n, bool)
    xx, zz = np.meshgrid(lo[0]+(np.arange(n[0])+.5)*h, lo[2]+(np.arange(n[2])+.5)*h, indexing='ij')
    def fill(t, out):
        for j in range(n[1]):
            s = t.section(plane_origin=[0, lo[1]+(j+.5)*h, 0], plane_normal=[0, 1, 0]); g = None
            if s is None: continue
            for l in s.discrete: q = Polygon(l[:, [0, 2]]).buffer(0); g = q if g is None else g.symmetric_difference(q)
            shapely.prepare(g); out[:, j, :] = shapely.contains_xy(g, xx, zz)
    fill(M.tm(hub), vox); fill(M.tm(scr), st); vox |= st; el = np.argwhere(vox); N = n+1
    cn = np.stack([(el[:, 0]+i)*N[1]*N[2]+(el[:, 1]+j)*N[2]+el[:, 2]+k for k in (0, 1) for j in (0, 1) for i in (0, 1)], 1); used, inv = np.unique(cn, return_inverse=True); inv = inv.reshape(cn.shape); nn = len(used)
    xyz = np.c_[used//(N[1]*N[2]), used//N[2] % N[1], used % N[2]]*h+lo; ce = xyz[inv].mean(1); isc = st[tuple(el.T)]
    K0, CB = Ke(h); mod = np.where(isc, 200000.0, E_); dof = (inv[:, :, None]*3+np.arange(3)).reshape(len(el), 24)
    A = sp.coo_matrix(((K0.ravel()[None]*mod[:, None]).ravel(), (np.repeat(dof, 24, 1).ravel(), np.tile(dof, (1, 24)).ravel())), shape=(3*nn, 3*nn)).tocsr()
    surf = np.bincount(inv.ravel(), minlength=nn) < 8; spar = np.hypot(xyz[:, 0]-X, xyz[:, 2]-Z) < p['sparD']/2+.2+.75*h; glue = (xyz[:, 2] > BZ+M.HUB['top']-.6*h) & surf
    dy, dz = xyz[:, 1]-Y, xyz[:, 2]-BZ; rb = np.hypot(dy, dz); wall = (rb < p['boomD']/2+.15+.75*h) & (rb > 9) & (np.abs(np.degrees(np.arctan2(dz, dy))) > 45) & surf
    def load(front):
        a = (xyz[:, 0]-H['x0']) if front else (H['x1']-xyz[:, 0]); Mm = T*((H['x0']-p['liftX'][0]) if front else (p['liftX'][1]-H['x1']))      # a = 입구에서 안쪽
        i = np.where(wall & (a > -1e-6) & (a < L+1e-6))[0]; lv = np.round((a[i]-a[i].min())/h).astype(int); nl = lv.max()+1
        al = np.bincount(lv, a[i])/np.bincount(lv); wl = np.where((np.arange(nl) == 0) | (np.arange(nl) == nl-1), .5, 1)*h      # 12-20: 층 자리 al 에서 선하중 q = c0 + c1 a 를 풀어 합힘 = T, 입구 모멘트 = -Mm 이 정확히 맞게 (예전 식은 격자 자리 차이로 합힘이 +-15 % 틀림)
        c0, c1 = np.linalg.solve([[wl.sum(), (wl*al).sum()], [(wl*al).sum(), (wl*al*al).sum()]], [T, -Mm]); ql = c0+c1*al; q = ql[lv]; nz, ny = dz[i]/rb[i], dy[i]/rb[i]; act = np.clip(nz*np.sign(q), 0, None)
        g = act*np.abs(q)*wl[lv]/np.bincount(lv, act*np.abs(nz), minlength=nl)[lv]; f = np.zeros(3*nn); f[3*i+1] = g*ny; f[3*i+2] = g*nz; return f, dict(힘N=round(f[2::3].sum(), 1), 입구굽힘Nm=round(-(f[2::3]*a).sum()/1000, 2), 식=round(Mm/1000, 2), 최대선하중=round(float(np.abs(ql).max()), 1), 관누름MPa=round(float(np.abs(ql).max()/p['boomD']), 2))
    out = {}; keep = ~isc; near = np.hypot((ce[:, 0][:, None]-np.array(H['screws'])), (ce[:, 1]-H['sy'])[:, None]).min(1) < 4
    for name, fr, gl in [c for c in (('둘 다 100 %', (True, False), False), ('뒤만 100 %', (False,), True), ('앞만 100 %', (True,), True), ('접착 둘 다 100 %', (True, False), True)) if ONLY is None or c[0].startswith(ONLY)]:
        R = [load(k) for k in fr]; f = sum(r[0] for r in R); fd = np.repeat(~(spar | glue if gl else spar), 3); ii = np.where(fd)[0]; Aa = A[ii][:, ii]; d = Aa.diagonal(); t0 = time.time()
        sol, info = cg(Aa, f[ii], rtol=1e-6, maxiter=30000, M=LinearOperator(Aa.shape, lambda v: v/d)); assert info == 0; u = np.zeros(3*nn); u[ii] = sol
        s = np.einsum('ij,ej->ei', CB, u[dof])*mod[:, None]; m = s[:, [0, 5, 4, 5, 1, 3, 4, 3, 2]].reshape(-1, 3, 3); s1 = np.linalg.eigvalsh(m)[:, 2]; tau = np.hypot(s[:, 3], s[:, 5])
        far = keep & ~near; ks = np.where(keep)[0]; tr = cKDTree(ce[ks]); hot = ks[(s1[ks] > np.percentile(s1[ks], 98)) | (tau[ks] > np.percentile(tau[ks], 98)) | (s[ks, 1] > np.percentile(s[ks, 1], 98))]      # 반지름 2 mm 안 평균 (격자에 덜 흔들리는 값)
        av = np.array([m[ks[q]].mean(0) for q in tr.query_ball_point(ce[hot], 2.0)]); fh = ~near[hot]; ev_ = np.linalg.eigvalsh(av[fh])[:, 2]; hf = hot[fh]; avl = dict(주응력=np.round(ce[hf[ev_.argmax()]]-[0, Y, BZ], 1).tolist(), 층사이당김=np.round(ce[hf[av[fh][:, 1, 1].argmax()]]-[0, Y, BZ], 1).tolist(), 층사이전단=np.round(ce[hf[np.hypot(av[fh][:, 0, 1], av[fh][:, 1, 2]).argmax()]]-[0, Y, BZ], 1).tolist()); avg = dict(주응력=round(float(np.linalg.eigvalsh(av[fh])[:, 2].max()), 1), 층사이당김=round(float(av[fh][:, 1, 1].max()), 1), 층사이전단=round(float(np.hypot(av[fh][:, 0, 1], av[fh][:, 1, 2]).max()), 1))
        pc = lambda a: [round(float(np.percentile(a[far], z)), 1) for z in (99, 99.9, 100)]; v = np.argsort(-np.where(far, s1, -1e9)); j1 = int(np.argmax(np.where(far, s[:, 1], -1e9))); j2 = int(np.argmax(np.where(far, tau, -1e9)))
        Fs = [round(float(s[isc & (np.abs(ce[:, 0]-x) < 4) & (np.abs(ce[:, 2]-BZ) < .6*h), 2].sum()*h*h)) for x in H['screws']]
        out[name] = dict(평균2mm_최대=avg, 하중=[r[1] for r in R], 주응력_99_999_최대=pc(s1), 층사이당김_99_999_최대=pc(s[:, 1]), 층사이전단_99_999_최대=pc(tau), 나사N=Fs, 나사둘레주응력_99=round(float(np.percentile(s1[keep & near], 99)), 1), 처짐mm=round(float(np.abs(u[2::3]).max()), 3),
            제일센곳=[[*np.round(ce[i]-[0, Y, BZ], 1).tolist(), round(float(s1[i]), 1)] for i in v[:200:40]], 층사이당김_최대자리=[*np.round(ce[j1]-[0, Y, BZ], 1).tolist(), round(float(s[j1, 1]), 1)], 층사이전단_최대자리=[*np.round(ce[j2]-[0, Y, BZ], 1).tolist(), round(float(tau[j2]), 1)], 평균2mm_자리=avl); print(name, json.dumps(out[name], ensure_ascii=False), f'{time.time()-t0:.0f}s', flush=True)
    return dict(격자=h, 요소=len(el), 무게g=round(hub.volume()*.00124, 1), E=E_, 경우=out)
if __name__ == '__main__':
    a = sys.argv[1:]; p = json.load(open(a[0])) if a else v3_params.read(); ONLY = a[3] if len(a) > 3 else None; r = run(p, float(a[1]) if len(a) > 1 else 1.2)
    print(r['요소'], r['무게g'], 'g'); len(a) > 2 and json.dump(r, open(a[2], 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
