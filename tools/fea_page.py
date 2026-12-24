"""구조 해석 4단계: 보기 자료. python tools/fea_page.py -> v3_3d/fea_data.json (fea.html 이 읽음). 색 = 안전율, 움직임 = 뼈대 모델 처짐."""
import fea_core as C, fea_global as FG, numpy as np, pickle, json, base64, datetime, math, trimesh
G = pickle.load(open(C.WORK/'geom.pkl', 'rb')); D = pickle.load(open(C.WORK/'global.pkl', 'rb')); P = G['meta']; p = P['p']; GE = G['geo']; key = D['key']; XN = np.array(D['X']); VT = P['VT']; ZT = VT['ZT']
CASES = [('당김 3.8 g + 앞 모터', '당김 3.8 g'), ('호버 100 % (4개 모두)', '호버 100 %'), ('호버 한 모터만 100 % (나머지 55 % 호버)', '한 모터만 100 %'), ('하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)', '하드 랜딩 15.6 g'), ('V 꼬리 피치 100 km/h + 3.8 g', '꼬리 피치 100 km/h'), ('V 꼬리 요 100 km/h (옆미끄럼)', '꼬리 요 100 km/h'), ('네 발 15.6 g + 앞으로 끌림 0.4 + 짐', '하드 랜딩 + 끌림'), ('한 발 3 g + 옆 끌림 0.4', '한 발 착지 + 미끄럼')]
HARD = '하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)'; sub_ = lambda c: HARD if c.startswith('네 발') else c      # 허브·꼬리 블록은 끌림 경우를 따로 안 풀어 하드 랜딩 값
LEGK = {'네 발 15.6 g + 앞으로 끌림 0.4 + 짐': '네 발 15.6 g + 앞으로 끌림 0.4 + 짐', '하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)': '네 발 15.6 g 곧게 + 짐', '한 발 3 g + 옆 끌림 0.4': '한 발 3 g + 옆 끌림 0.4'}
load = lambda n: pickle.load(open(C.WORK/f'local_{n}.pkl', 'rb')) if (C.WORK/f'local_{n}.pkl').exists() else None
def deci(V, F, size, tol=.12):
    import manifold3d as m3; m = m3.Manifold(m3.Mesh(np.asarray(V, np.float32), np.asarray(F, np.uint32))); m = m.simplify(tol) if m.status() == m3.Error.NoError else None
    if m: q = m.to_mesh(); V, F = np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts).astype(int)
    V, F = trimesh.remesh.subdivide_to_size(V, F, size, max_iter=12); t = trimesh.Trimesh(V, F, process=True); return np.asarray(t.vertices), np.asarray(t.faces)
def tube(a, b, d, n=20, st=12.):      # 겉면 격자 + 양끝 뚜껑
    a, b = np.array(a, float), np.array(b, float); L = np.linalg.norm(b-a); e = (b-a)/L; p1 = np.cross(e, [0, 0, 1.] if abs(e[2]) < .9 else [1., 0, 0]); p1 /= np.linalg.norm(p1); p2 = np.cross(e, p1); m = max(1, int(np.ceil(L/st))); t = np.arange(n)*2*np.pi/n; R = d/2*(np.cos(t)[:, None]*p1+np.sin(t)[:, None]*p2)
    V = np.vstack([a+e*L*k/m+R for k in range(m+1)]+[a[None], b[None]]); q = lambda k, i: k*n+i % n; F = [f for k in range(m) for i in range(n) for f in ((q(k, i), q(k, i+1), q(k+1, i+1)), (q(k, i), q(k+1, i+1), q(k+1, i)))]; F += [(len(V)-2, q(0, i+1), q(0, i)) for i in range(n)]+[(len(V)-1, q(m, i), q(m, i+1)) for i in range(n)]; return V, np.array(F)
# ---- 변위: 가까운 뼈대 마디 둘 사이를 이음
def chain(pred, axis): k = [(q, key[q]) for q in key if pred(q)]; k.sort(key=lambda t: XN[t[1]][axis]); return [t[1] for t in k], axis
def move(V, ch, u): ids, ax = ch; xs = XN[ids][:, ax]; i = np.clip(np.searchsorted(xs, V[:, ax])-1, 0, max(len(ids)-2, 0)); j = np.minimum(i+1, len(ids)-1); t = np.clip((V[:, ax]-xs[i])/np.maximum(xs[j]-xs[i], 1e-6), 0, 1)[:, None]; U = u.reshape(-1, 6); f = lambda a: U[a, :3]+np.cross(U[a, 3:], V-XN[a]); ids = np.array(ids); return (1-t)*f(ids[i])+t*f(ids[j])
wing = chain(lambda q: q[0] == 'w', 1); boom = lambda s: chain(lambda q: q[0] == 'b' and q[1] == s, 0); bodyc = chain(lambda q: q[0] == 'f', 0); tailc = chain(lambda q: q[0] == 't', 0); vee = lambda s: chain(lambda q: q[0] == 'v' and q[1] == s, 1); hubc = lambda s: ([key[('hub', s)]], 0)
PARTS = []; SFV = {c: [] for c, _ in CASES}; UV = {c: [] for c, _ in CASES}; VV, FF, nv = [], [], 0
def near(pt, sf, V, R=2.5):      # 점마다 반지름 R 안 안전율의 25 % 값 (한 점 꼭대기에 안 끌려가게)
    d, i = C.cKDTree(pt).query(V, k=12, distance_upper_bound=max(R, 4.), workers=2); ok = np.isfinite(d); s = np.where(ok, np.append(sf, np.nan)[np.where(ok, i, len(sf))], np.nan)
    with np.errstate(all='ignore'): import warnings; warnings.simplefilter('ignore'); return np.nanpercentile(s, 25, axis=1)
def put(name, V, F, ch, sf):      # sf = f(경우, V) → 안전율 배열 또는 None (계산 안 함)
    global nv; PARTS.append(dict(name=name, v0=nv, n=len(V), calc=sf is not None)); VV.append(V); FF.append(F+nv); nv += len(V)
    for c, _ in CASES:
        s = sf(c, V) if sf else None; SFV[c].append(np.full(len(V), np.nan) if s is None else s); UV[c].append(move(V, ch, D['cases_u'][c]))
E = {c: D['cases'][c]['E'] for c, _ in CASES}; EL = D['el']
def beam_sf(pre, D_, I, A, lim, ax, s=None, inn=None):      # 관: 가까운 요소의 굽힘 응력
    ids = [i for i, (a, b, n) in enumerate(EL) if n.startswith(pre) and (s is None or XN[a][1]*s > 0)]
    def f(c, V):
        o = np.zeros(len(V)); 
        for i in ids:
            a, b, _ = EL[i]; x0, x1 = XN[a][ax], XN[b][ax]; k = (V[:, ax] >= min(x0, x1)-1) & (V[:, ax] <= max(x0, x1)+1); fa, fb = E[c][i]; t = (V[k, ax]-x0)/(x1-x0); M = np.hypot((1-t)*fa[4]+t*fb[4], (1-t)*fa[5]+t*fb[5]); w = inn is not None and max(abs(x0), abs(x1)) <= inn[0]+1; o[k] = np.maximum(o[k], M*D_/2/(I+(inn[1] if w else 0))+abs(fa[0])/(A+(inn[2] if w else 0)))      # inn = 속 보강관 (끝까지 거리, I, A)
        return lim/np.maximum(o, .5)
    return f
def wing_sf(side):      # 껍질: 굽힘 (나란한 몫) + 비틀림 전단 → 층 사이
    pt = load('wroot'); pb = load('wbend'); ids = [i for i, (a, b, n) in enumerate(EL) if n == '날개 껍질' and XN[a][1]*side > 0]; ws = FG.model()[1]['wing']; ys = sorted(ws)
    def f(c, V):
        s = np.full(len(V), 6.); y = np.abs(V[:, 1])
        for i in ids:
            a, b, _ = EL[i]; y0, y1 = abs(XN[a][1]), abs(XN[b][1]); q = ws[min(ys, key=lambda v: abs(v-max(y0, y1)))]; k = (y >= y0) & (y <= y1); fa, fb = E[c][i]; sg = max(np.hypot(fa[4], fa[5]), np.hypot(fb[4], fb[5]))*np.abs(V[k, 2]-q['cb'])/q['I']; tau = abs(fa[3])/(2*q['Am']*.5); s[k] = 20/np.maximum(sg/2+np.hypot(sg/2, tau), .1)
        if pt is not None: k = y < 185; W = V[k]*[1, side, 1]; t = np.fmin(near(pt['q'], pt['sf'][c], W), near(pb['q'], pb['sf'][c], W)); s[k] = np.where(np.isnan(t), 6., t)      # 뿌리 조각은 입체 해석 (비틀림 · 스파 따라 휨 가운데 나쁜 쪽)
        return s
    return f
def field(pk, sfname, mir=False):      # 부품 유한요소 결과
    def f(c, V):
        s = pk['sf'].get(sfname(c)) if pk else None; return None if s is None else near(pk['q'], s, V*[1, -1, 1] if mir else V)
    return f
def rigid(V, U):      # 온몸이 통째로 움직인 몫 (받침 없는 계산이라 뜻 없음) 을 몸통 기준으로 뺌
    k = np.zeros(len(V), bool); [k.__setitem__(slice(p['v0'], p['v0']+p['n']), True) for p in PARTS if p['name'].startswith('몸통 조각')]; o = V[k].mean(0); r = V-o; J = np.zeros((len(V), 3, 6)); J[:, 0, 0] = J[:, 1, 1] = J[:, 2, 2] = 1; J[:, 0, 4], J[:, 0, 5], J[:, 1, 3], J[:, 1, 5], J[:, 2, 3], J[:, 2, 4] = r[:, 2], -r[:, 1], -r[:, 2], r[:, 0], r[:, 1], -r[:, 0]; s = np.linalg.lstsq(J[k].reshape(-1, 6), U[k].ravel(), rcond=None)[0]; return U-J@s
def main():
    global nv; D['cases_u'] = D['u']; bp = pickle.load(open((sorted(C.WORK.glob('var_카본다리.pkl')) or sorted(C.WORK.glob('body_*.pkl')))[-1], 'rb'))['page']; I = lambda D_, d: math.pi/64*(D_**4-d**4); A = lambda D_, d: math.pi/4*(D_**2-d*d)
    bf = lambda c, V: near(bp[c][0], bp[c][1], V)
    for i in range(4): put(f'몸통 조각 {i+1}', *deci(*GE[f'fp{i+1}'], 10, .2), bodyc, bf)
    put('뒤 뚜껑 (나사 10개로 묶음, 색 없음: 안전율 4.4 이상)', *deci(*GE['hatch'], 12, .1), bodyc, None); put('배터리 윗뚜껑 (계산 안 함)', *deci(*GE['lid'], 30), bodyc, None); put('코 연장 고리 (계산 안 함)', *deci(*GE['nring'], 30), bodyc, None)
    nz = {'당김 3.8 g + 앞 모터': '당김 3.8 g + 앞 모터', '하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)': '하드 랜딩 15.6 g + 옆 2 g (고르게 = 나쁜 쪽)', 'V 꼬리 피치 100 km/h + 3.8 g': '당김 3.8 g + 앞 모터'}
    for n, k in (('모터 어댑터 32', 'adapter'), ('코 플러그 19', 'plug')): put(n, *deci(*GE[k], 9), bodyc, field(load(k), lambda c: nz.get(sub_(c))))
    put('앞 모터', *tube((-81.75, 0, p['trZ']), (-38.75, 0, p['trZ']), 43, 24, 60), bodyc, None)
    X, Z = p['sparX'], p['sparZ']; SL = FG.SLEEVE; put('안쪽 스파 Ø20/18 + 속 보강관 Ø18/14', *tube((X, -405, Z), (X, 405, Z), 20), wing, beam_sf('안쪽 스파', 20, I(20, 18), A(20, 18), 200, 1, inn=(SL['half'], I(SL['D'], SL['d']), A(SL['D'], SL['d'])))); hb = load('hub'); vb = load('vblock')
    for s, n in ((1, '오른쪽'), (-1, '왼쪽')):
        q = 'R' if s > 0 else 'L'; put(f'날개 {n}', *deci(*GE['wing'+q], 40, .2), wing, wing_sf(s)); put(f'에일러론 {n} (계산 안 함)', *deci(*GE['ail'+q], 60), wing, None); put(f'바깥 스파 Ø14/12 {n}', *tube((X, s*408, Z), (X, s*905, Z), 14), wing, beam_sf('바깥 스파', 14, I(14, 12), A(14, 12), 200, 1, s)); put(f'이음 봉 Ø12 {n}', *tube((X, s*305, Z), (X, s*505, Z), 12), wing, beam_sf('이음 봉', 12, I(12, 0), A(12, 0), 320, 1, s))
        V, F = deci(*GE['hub'], 9, .2); V = V*[1, s, 1]; F = F if s > 0 else F[:, ::-1]; put(f'붐 허브 {n}', V, F, hubc(s), field(hb, sub_, s < 0))
        for a, b in P['tubes'][0]+P['tubes'][1]: put(f'붐관 Ø25/23 {n}', *tube((a, s*p['boomY'], p['boomZ']), (b, s*p['boomY'], p['boomZ']), 25, 24, 14), boom(s), beam_sf('붐관', 25, I(25, 23), A(25, 23), 200, 0, s))
        for xj in P['XH']: put('접이 관절 (사는 것, 허용값 모름)', *tube((xj-50, s*p['boomY'], p['boomZ']), (xj+50, s*p['boomY'], p['boomZ']), 29, 20, 60), boom(s), None)
        for lx in p['liftX']: put('리프트 모터', *tube((lx, s*p['boomY'], p['boomZ']+12), (lx, s*p['boomY'], p['boomZ']+46), 55.6, 24, 80), boom(s), None)
        gm = math.radians(VT['G'])
        def vs(c, V, s=s):
            o = np.full(len(V), 6.); w = np.hypot(V[:, 1], V[:, 2]-ZT)
            for i, (a, b, nm) in enumerate(EL):
                if nm != 'V 판 껍질' or XN[a][1]*s <= 0: continue
                w0, w1 = [np.hypot(XN[q][1], XN[q][2]-ZT) for q in (a, b)]; k = (w >= w0) & (w <= w1); fa, fb = E[c][i]; mloc = max(np.hypot(fa[4], fa[5]), np.hypot(fb[4], fb[5])); d = np.abs((V[k, 1]*s)*math.sin(gm)-(V[k, 2]-ZT)*math.cos(gm)); sg = mloc*d/2100; tau = abs(fa[3])/(2*1100*.5); o[k] = 20/np.maximum(sg/2+np.hypot(sg/2, tau), .1)
            return o
        for nm in GE:
            if nm.startswith(('vt_V 판', 'vt_러더')) and n in nm: put(nm[3:], *deci(*GE[nm], 25), vee(s), vs if '고정' in nm else None)
        rx = P['rodx'][0 if s > 0 else 1]; f_ = lambda w: (rx, s*w*math.cos(gm), ZT+w*math.sin(gm)); put(f'V 판 관 Ø10/8 {n}', *tube(f_(7), f_(240), 10, 14), vee(s), beam_sf('V 판 관', 10, I(10, 8), A(10, 8), 200, 1, s))
    put('꼬리관 Ø22/20', *tube((454, 0, ZT), (882, 0, ZT), 22), tailc, beam_sf('꼬리관', 22, I(22, 20), A(22, 20), 200, 0)); put('V 꼬리 가운데 블록', *deci(*GE['vblock'], 9, .2), ([key[('t', 882)]], 0), field(vb, sub_))
    for n, k in (('다리 틀 앞', 'front'), ('다리 틀 뒤', 'rear')): put(n, *deci(*GE['frame_'+k], 12, .2), bodyc, field(load('leg_'+k), lambda c, k=k: None if c.startswith('한 발') and k == 'rear' else LEGK.get(c)))
    put('타공판 06 (계산 안 함)', *deci(*GE['leg_plate'], 60), bodyc, None)
    V, F = np.vstack(VV), np.vstack(FF); lo, sc = V.min(0), np.ptp(V, 0)/65000; b64 = lambda a: base64.b64encode(a.tobytes()).decode(); out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=P['git'], nv=len(V), lo=lo.tolist(), sc=sc.tolist(), v=b64(np.round((V-lo)/sc).astype('<u2')), f=b64(F.astype('<u4')), parts=PARTS, cases=[])
    for c, lab in CASES: s = np.concatenate(SFV[c]); q = np.where(np.isnan(s), 255, np.clip(np.round(s*40), 0, 240)).astype(np.uint8); U = np.vstack(UV[c]); U = rigid(V, U); m = float(np.abs(U).max()); out['cases'].append(dict(label=lab, full=c, max=round(float(np.linalg.norm(U, axis=1).max()), 1), us=m/32000, sf=b64(q), u=b64(np.round(U/(m/32000)).astype('<i2')))); print(lab, 'max mm', round(m, 1), '안전율 최소', np.nanmin(s).round(2))
    f = C.ROOT/'v3_3d/fea_data.json'; f.write_text(json.dumps(out, ensure_ascii=False), encoding='utf8'); print('마디', len(V), '삼각형', len(F), f.stat().st_size//1024, 'KB')
if __name__ == '__main__': main()
