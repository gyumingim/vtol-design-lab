"""12-25 G-code 에 실제로 놓인 플라스틱을 비행기 자리의 0.5 mm 칸에 담음 → 해석이 G-code 보다 많은 재료를 쓰지 않게.
python tools/gcode_fill.py wing <PLA_2_날개.3mf> <결과 npz>  : 날개 2·3 오른쪽 (주머니 둘레)
solid = 벽·위아래 껍질·꽉 채움·동심원 껍질 수정자 안의 선이 칸에서 차지하는 몫, spars = 성긴 채움 (자이로이드) 의 몫."""
import sys, zipfile, re, collections, pathlib, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); FA = np.pi/4*1.75**2      # 필라멘트 단면 (압출 배율 0.98 은 E 에 이미 들어 있음)
def moves(f, pl):      # 판 → {물체 번호: (선분 (x0 y0 x1 y1 z 부피), 성긴 채움인지)}
    t = zipfile.ZipFile(f).read(f'Metadata/plate_{pl}.gcode').decode('utf8', 'replace'); x = y = z = 0.; ob = -1; ty = ''; O = collections.defaultdict(list)
    for l in t.splitlines():
        if l[:1] == ';':
            if l.startswith('; Z_HEIGHT:'): z = float(l.split(':')[1])
            elif l.startswith('; FEATURE:'): ty = l[10:].strip()
            elif 'start printing object' in l: ob = int(l.split(':')[1])
            elif 'stop printing object' in l: ob = -1
        elif l[:3] in ('G1 ', 'G2 ', 'G3 '):
            q = dict(re.findall(r'([XYEIJ])(-?\d*\.?\d+)', l.split(';')[0])); nx, ny, e = float(q.get('X', x)), float(q.get('Y', y)), float(q.get('E', 0))
            if e > 0 and ('X' in q or 'Y' in q) and not any(s in ty for s in ('upport', 'rim', 'kirt', 'Custom', 'tower')):
                sp = 1. if ty == 'Sparse infill' else 0.; ow = ty in ('Outer wall', 'Overhang wall')
                if l[:2] == 'G1' or 'I' not in q and 'J' not in q: O[ob].append((x, y, nx, ny, z, e*FA, sp, ow))
                else:      # 원호를 잘게
                    cx, cy = x+float(q.get('I', 0)), y+float(q.get('J', 0)); a0, a1 = np.arctan2(y-cy, x-cx), np.arctan2(ny-cy, nx-cx); r = np.hypot(x-cx, y-cy); d = (a1-a0) % (2*np.pi) if l[:2] == 'G3' else -((a0-a1) % (2*np.pi)); d = d or 2*np.pi; m = max(2, int(abs(d)*r/.4)+1); a = a0+d*np.linspace(0, 1, m+1); X, Y = cx+r*np.cos(a), cy+r*np.sin(a); O[ob] += [(X[i], Y[i], X[i+1], Y[i+1], z, e*FA/m, sp, ow) for i in range(m)]
            x, y = nx, ny
    return {k: np.array(v, float) for k, v in O.items()}
def place(v, m):      # 판 좌표 → STL 좌표 (90도씩 네 방향 가운데 겉벽이 가장 맞는 것). 돌려준 선분도 같은 꼴
    from scipy.spatial import cKDTree
    b = m.bounds; s, fi = trimesh.sample.sample_surface(m, 150000, seed=1); nf = m.face_normals[fi]; T = cKDTree(s); w = v[v[:, 7] == 1]; e = w[:, :4].reshape(-1, 2); pc = (e.min(0)+e.max(0))/2; bc = b.mean(0)[:2]; best = None; q = w[np.linspace(0, len(w)-1, 20000).astype(int)]
    for k in range(4):
        a = k*np.pi/2; R = np.round([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]); X = (q[:, :2]-pc)@R.T+bc; Q_ = np.c_[X, q[:, 4]-.1+b[0][2]]; j = T.query(Q_)[1]; j = np.median(np.abs(((Q_-s[j])*nf[j]).sum(1))); D = float(np.median(T.query(Q_)[0]))+abs(float(j)-.25)*3      # 겉벽 가운데는 겉면에서 0.25 안쪽
        if best is None or D < best[0]: best = (D, k, R)
    R = best[2]; o = v.copy(); o[:, :2] = (v[:, :2]-pc)@R.T+bc; o[:, 2:4] = (v[:, 2:4]-pc)@R.T+bc; o[:, 4] = v[:, 4]+b[0][2]; return o, best[:2]
def voxel(v, back, lo, D, d=.5, lh=.2):
    """선분 → 칸마다 놓인 부피 몫. back = STL 좌표 → 비행기 좌표. 선 폭 = 부피 / (길이 x 층 높이)."""
    L = np.hypot(v[:, 2]-v[:, 0], v[:, 3]-v[:, 1]); v = v[L > 1e-4]; L = L[L > 1e-4]; W = np.minimum(v[:, 5]/(L*lh), .8); t = (v[:, 2:4]-v[:, :2])/L[:, None]; nr = np.c_[-t[:, 1], t[:, 0]]; n = np.maximum(1, np.ceil(L/.2)).astype(int); out = np.zeros(int(np.prod(D))); c = np.cumsum(n); a = 0; tot = 0.
    while a < len(v):
        b = max(a+1, np.searchsorted(c, (c[a-1] if a else 0)+800000)); i = np.repeat(np.arange(a, b), n[a:b]); s = (np.arange(len(i))-np.repeat(c[a:b]-n[a:b]-(c[a-1] if a else 0), n[a:b])+.5)/n[i]; P = v[i, :2]+s[:, None]*(v[i, 2:4]-v[i, :2]); q = v[i, 5]/n[i]/20
        for u in (-.4, -.2, 0, .2, .4):
            for k in (.125, .375, .625, .875):
                X = back(np.c_[P+nr[i]*(u*W[i])[:, None], v[i, 4]-lh*k]); j = np.floor((X-lo)/d).astype(int); ok = np.all((j >= 0) & (j < D), 1); out += np.bincount(np.ravel_multi_index(j[ok].T, D), q[ok], minlength=len(out))
        tot += v[a:b, 5].sum(); a = b
    return (out.reshape(D)/d**3).astype(np.float32), tot
def wing(f, dst, pieces=(1, 2, 3), yr=None):      # yr = (y0, y1): 그 구간만 담음 (메모리 줄이기)
    import make_v3 as M, v3_params, make_3mf as K; p = v3_params.read(); D_ = M.design(p); src = pathlib.Path(f).parent.parent; full = next(src.glob('02_날개_오른쪽*참고용*')); wg = M.man(trimesh.load(full)); ys = [0]+[c or D_['pocketY'][1] for c in M.CUTS]+[2000]; lo = np.array([140., 100., 45.]); D = np.array([440, 940, 104])
    if yr: lo[1] = yr[0]; D[1] = int(round((yr[1]-yr[0])*2))
    S = np.zeros(D, np.float32); G = np.zeros(D, np.float32)
    K._P.append(p); out = {}
    for k in pieces:
        A = np.array(M.UP_L if k-1 in M.TIP_DOWN else M.UP_R, float)
        m = trimesh.load(next(src.glob(f'02_날개조각_오른쪽_{k}of5*'))); r = M.tm(wg ^ M.box(0, 600, ys[k-1], ys[k], -50, 200)); mn = (r.vertices@A.T).min(0); mn = mn-m.bounds[0]; assert np.allclose(np.ptp(r.vertices@A.T, axis=0), m.extents, atol=.05); back = lambda q, A=A, mn=mn: (q+mn)@A
        g = moves(f, k); best = None
        for ob, v in g.items():      # 오른쪽 조각 = 판에서 겉벽이 STL 에 더 잘 맞는 물체 (왼쪽은 거울)
            o, sc = place(v, m); print('  조각', k, '물체', ob, 'g', round(v[:, 5].sum()*1.24e-3, 1), '맞춤', sc)
            if best is None or sc[0] < best[0]: best = (sc[0], o)
        v = best[1]; assert best[0] < .8, best[0]; x = back(np.c_[(v[:, :2]+v[:, 2:4])/2, v[:, 4]-.1]); sh = np.zeros(len(v), bool)      # 동심원 100 % 껍질 수정자 안의 채움 선 = 꽉 찬 선
        for n, z, c in K.wingmods(k):
            if c is not K.SHELL and c.get('sparse_infill_pattern') != 'concentric': continue
            if isinstance(z, tuple):
                if z[0] == 'pocket': z = M.add(*[D_['pocket'].translate([a, 0, c_]) for a, c_ in [(K.W2*np.cos(q), K.W2*np.sin(q)) for q in np.linspace(0, 2*np.pi, 17)[:16]]])^K.bx(0, 600, D_['pocketY'][0]-2.7, D_['pocketY'][1])
                elif z[0] == 'rods': z = M.add(*[K.cy(M.ROD[0], M._midz(wg, c_), M.ROD[1], K.W1, c_-M.ROD[2]-2, c_+M.ROD[2]+2) for c_ in z[1:]])
                else: continue
            t = M.tm(z); i = np.where(np.all((x > t.bounds[0]-.1) & (x < t.bounds[1]+.1), 1) & (v[:, 6] == 1))[0]
            if len(i): sh[i[np.concatenate([M.trimesh.proximity.signed_distance(t, x[i[a_:a_+4000]]) for a_ in range(0, len(i), 4000)]) > -.05]] = True      # 나눠서: 한꺼번에 재면 RAM 15.9 GB (12-26)
        so = (v[:, 6] == 0) | sh; a, _ = voxel(v[so], back, lo, D); b, _ = voxel(v[~so], back, lo, D); S += a; G += b; out[f'조각 {k}'] = [round(float(q)*1.24e-3, 2) for q in (v[v[:, 6] == 0, 5].sum(), v[sh, 5].sum(), v[~so, 5].sum())]; print('  조각', k, 'g (벽·껍질, 동심원 껍질, 성긴 채움)', out[f'조각 {k}'], '칸에 담은 g', round(float((a.sum()+b.sum())*.125*1.24e-3), 2), flush=True)
    np.savez_compressed(dst, solid=S, sparse=G, lo=lo, d=.5, info=repr(out), src=str(f))
def legs(f7, pl7, f8, pl8, dst):      # 다리 틀 앞·뒤 (07 + 08 두 개, 비행기 좌표) 와 08 하나 (자기 좌표)
    import legs2 as L2; o = {}; dz = int(max(L2.SUS['st']-25., 0)+1.5)      # 12-25: 행정이 늘면 08 통이 아래로 길어짐
    def part(f, pl, m, R):
        t = trimesh.Trimesh(M_tm(m).vertices@R.T, M_tm(m).faces, process=False); mn = t.bounds[0].copy(); t.vertices -= mn; g = moves(f, pl); assert len(g) == 1, list(g); v, sc = place(next(iter(g.values())), t); print('  맞춤', sc, 'g', round(v[:, 5].sum()*1.24e-3, 2)); return v, lambda q: (q+mn)@R
    import make_v3 as M; M_tm = M.tm; v7, b7 = part(f7, pl7, L2.saddle(), L2.FLIP); v8, b8 = part(f8, pl8, L2.corner(), L2.LAYC)
    def two(v, back, lo, D): so = v[:, 6] == 0; return [voxel(v[k], back, lo, D)[0] if k.any() else np.zeros(D, np.float32) for k in (so, ~so)]
    for k in ('front', 'rear'):
        lo = np.array([90. if k == 'front' else 255., -135., -72.-dz]); D = np.array([120, 540, 184+2*dz]); q = L2.LEG[k]; rot = np.array([1., 1, 1]) if k == 'front' else np.array([-1., -1, 1]); s7 = two(v7, lambda x: b7(x)*rot+(np.array([0, 0, 0.]) if k == 'front' else np.array([405., 0, 0])), lo, D)
        for s in (1, -1): a = two(v8, lambda x: b8(x)*[s, s, 1]+[q['bar'], s*L2.FY, L2.BAR['z']], lo, D); s7 = [s7[0]+a[0], s7[1]+a[1]]
        o.update({k+'_solid': s7[0], k+'_sparse': s7[1], k+'_lo': lo}); print('  ', k, 'g', round(float(s7[0].sum()+s7[1].sum())*.125*1.24e-3, 1))
    lo = np.array([-15., -38., -58.-dz]); D = np.array([64, 100, 184+2*dz]); a = two(v8, b8, lo, D); o.update(corner_solid=a[0], corner_sparse=a[1], corner_lo=lo); np.savez_compressed(dst, src7=f'{f7}#{pl7}', src8=f'{f8}#{pl8}', **o)
if __name__ == '__main__': wing(sys.argv[2], sys.argv[3]) if sys.argv[1] == 'wing' else legs(sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), sys.argv[6])
