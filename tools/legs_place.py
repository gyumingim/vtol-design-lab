"""타공판·다리·레일 (출력 STL 06~09) 을 비행기 자리로 옮기는 행렬. 자리 = fuselage.html 그림 코드 (legParts · plateParts · RAIL), 눈대중 아님.
페이지의 출력 자세 (slimSTL) 와 비행기 자리 도형은 점 순서가 같음 → 두 점 무리를 맞춰 돌림·옮김을 정확히 구하고, 저장된 출력 STL 의 점이 페이지 출력 자세와 같은지도 봄.
좌표 = make_v3 와 같음 (mm, x 뒤로, y = 페이지 z, z 위). python tools/legs_place.py [결과 json] = 맞는지 검사 (겹침·땅·프롭)."""
import sys, json, math, pathlib, datetime, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params as VP, make_v3 as M
JS = r'''
window.__legs=()=>{ const k=10*SC, a=g=>{ const q=g.getAttribute('position').array, o=[]; for(let i=0;i<q.length;i+=3) o.push([q[i]*k,q[i+2]*k,q[i+1]*k]); return o; }, p=effW(hwP(P)), L=lastLeg.legs.filter(l=>l.geo), F=L.find(l=>l.sx<0), R=L.find(l=>l.sx>0), S=slimSTL(lastLeg), z=Math.min(...lastMount.pts.map(([x])=>section(Math.min(p.L,x),p).zb))-0.01;
 return {front:[a(F.geo),a(S[0][0])], rear:[a(R.geo),a(S[1][0])], rails:[a(mergeGeos([F.rail,R.rail])),a(S[2][0])], plate:[a(lastPlate.geo).map(q=>[q[0]+p.mx*k,q[1],q[2]+z*k]),a(lastPlate.geo)], solid:[F,R].map(l=>({v:a(l.outer),f:[...l.outer.getIndex().array],c:Object.fromEntries(Object.entries(l.cut).map(([n,v])=>[n,JSON.parse(JSON.stringify(v),(q,w)=>typeof w==='number'?w*k:w)]))})), zg:lastLeg.zg*k, slide:RAIL.slide*k, pushD:p.pushD*k, mount:lastMount.pts.map(([x,y])=>[x*k,y*k]), holes:lastLeg.legs.flatMap(l=>l.holes).map(([x,y])=>[x*k,y*k])}; };
'''
def page():
    js0 = VP.JS; ev = 'window.__v3=()=>'      # v3_params 의 창 없는 브라우저를 그대로 씀 (돌려주는 값만 다리로)
    try: VP.JS = js0.replace(ev, 'window.__v3=()=>window.__legs();window.__v3old=()=>', 1)+JS; return VP.read()
    finally: VP.JS = js0
def kabsch(a, b):      # b -> a (돌림 + 옮김, 거울 안 됨)
    a, b = np.array(a, float), np.array(b, float); ca, cb = a.mean(0), b.mean(0); u, _, vt = np.linalg.svd((b-cb).T@(a-ca)); d = np.sign(np.linalg.det(vt.T@u.T)); R = vt.T@np.diag([1, 1, d])@u.T
    T = np.eye(4); T[:3, :3] = R; T[:3, 3] = ca-R@cb; return T, float(np.abs(b@R.T+T[:3, 3]-a).max())
def leg_solids(d=None):
    """다리 앞·뒤 한 벌 (비행기 자리 manifold) = 겉 - (레일 자리 + 나사 머리 홈 + 걸쇠 창) 한 번에. 12-24: 페이지 geo 는 빈 자리끼리 겹쳐 슬라이서가 그 곳을 채웠음. 돌려줌: [(출력 STL 이름, 다리, 비행기 -> 출력 행렬)]"""
    d = d or page(); out = []; import manifold3d as m3
    for s, k, n in zip(d['solid'], ('front', 'rear'), ('07_다리_앞_한벌_PLA100_x0.75.stl', '08_다리_뒤_한벌_PLA100_x0.75.stl')):
        c = s['c']; body = M.man(trimesh.Trimesh(s['v'], np.array(s['f']).reshape(-1, 3)))
        def pr(q, z0, z1): q = np.array(q, float); a = np.dot(q[:, 0], np.roll(q[:, 1], -1))-np.dot(q[:, 1], np.roll(q[:, 0], -1)); return m3.Manifold.extrude(m3.CrossSection([q if a > 0 else q[::-1]]), z1-z0).translate([0, 0, z0])
        xR, xE, w0, w1 = c['step']; e = .001      # 층끼리 0.001 겹쳐 얇은 막이 안 남게
        hole = M.add(pr(c['O'], c['yL']-e, c['yTop']), pr(c['W'], c['yW'], c['yL']), M.box(xR, xE, w0, w1, c['yV'], c['yW']+e), pr(c['win'], c['yLow'], c['yW']+e), *[pr(q, c['yS'], c['yTop']) for q in c['slots']]); T, _ = kabsch(d[k][1], d[k][0]); out.append((n, body-hole, T))
    return out
def save_legs(dst):
    for n, m, T in leg_solids():
        g = M.tm(m); g.apply_transform(T); g.vertices -= g.bounds[0]; assert g.is_watertight and len(m.decompose()) == 1; g.export(pathlib.Path(dst)/n); print(n, g.extents.round(2), round(g.volume/1000, 2), 'cm3')
def load(k): return trimesh.load(next(M.OUT.glob(k+'*.stl')))
def placed(info=None, d=None):
    """[(이름, 메시)] : 타공판, 다리 앞·뒤 한 벌, 레일 앞·뒤. 출력 STL 그대로 옮긴 것."""
    from scipy.spatial import cKDTree
    d = d or page(); out = []; chk = {}
    for k, f, n in (('plate', '06_', '타공판'), ('front', '07_', '다리 앞 한 벌'), ('rear', '08_', '다리 뒤 한 벌')):
        T, e = kabsch(*d[k]); t = load(f); g = float(np.abs(np.ptp(np.array(d[k][1]), axis=0)-t.extents).max()); chk[n] = dict(맞춤오차=round(e, 4), 저장STL_페이지차=round(g, 3)); t.apply_transform(T); out.append((n, t))
    A, B = (np.array(q) for q in d['rails']); h = len(A)//2; t = load('09_'); c = t.split(only_watertight=False); ym = (B[:h, 1].max()+B[h:, 1].min())/2
    for i, n in ((0, '다리 레일 앞'), (1, '다리 레일 뒤')):
        s = slice(i*h, (i+1)*h); T, e = kabsch(A[s], B[s]); q = trimesh.util.concatenate([x for x in c if (x.centroid[1] > ym) == bool(i)]); g = float(cKDTree(B[s]).query(q.vertices)[0].max()); chk[n] = dict(맞춤오차=round(e, 4), 저장STL_페이지차=round(g, 3)); q.apply_transform(T); out.append((n, q))
    if info is not None: info.update(chk=chk, zg=d['zg'], slide=d['slide'], pushD=d['pushD'], holes=d['holes'], mount=d['mount'])
    return out
def loops(t, z):
    from shapely.geometry import Polygon
    s = t.section([0, 0, 1], [0, 0, z]); return [] if s is None else sorted((q for q in (Polygon(l[:, :2]).buffer(0) for l in s.discrete) if q.area > .5), key=lambda q: -q.area)
def rail_fit(leg, rail, slide, dz=.25):
    """다리 받침 ↔ 레일을 z 마다 잘라 봄. 받침 = 가장 큰 고리 - 나머지 (빈 자리) 합. 다리 STL 은 빈 자리 2가지 (레일 자리, 몸통 장착 나사 머리 홈) 가 서로 겹쳐 있어 (면이 두 번 뒤집힘) manifold 부피가 음수로 나옴 → 이 방법으로.
    돌려줌: 제자리·앞으로 미는 길·내리는 길 겹침 (빈 자리가 다 비었을 때), 그리고 슬라이서가 겹친 자리를 채웠을 때 (지금 3mf 가 그럼) 레일과 겹치는 부피."""
    from shapely.ops import unary_union; from shapely.affinity import translate; import itertools
    rc = rail.split(only_watertight=False); zs = np.arange(rail.bounds[0][2]+dz/2, rail.bounds[1][2], dz); Lp, Rl, Ra, fil = {}, {}, {}, {}; arm = min(range(len(rc)), key=lambda i: rc[i].volume)      # arm = 눌러서 휘는 걸쇠 팔 (빼는 길에서는 뺌)
    for z in np.arange(zs[0], zs[-1]+13, dz):
        q = loops(leg, z) if z < leg.bounds[1][2] else []; Lp[round(z, 3)] = q[0].difference(unary_union(q[1:])) if q else None; fil[round(z, 3)] = unary_union([a.intersection(b) for a, b in itertools.combinations(q[1:], 2)]) if len(q) > 2 else None
    for z in zs:
        g = []; ga = []
        for i, c in enumerate(rc):
            q = loops(c, z)
            if q: g.append(q[0].difference(unary_union(q[1:])) if len(q) > 1 else q[0]); i != arm and ga.append(g[-1])
        Rl[round(z, 3)], Ra[round(z, 3)] = unary_union(g), unary_union(ga)
    def ov(D, dx, k, Rl=Rl): return sum(r.intersection(translate(D[round(z+k*dz, 3)], dx, 0)).area*dz for z, r in Rl.items() if D.get(round(z+k*dz, 3)) is not None)      # 다리를 dx 앞뒤로, k*dz 아래로
    return dict(제자리=round(ov(Lp, 0, 0), 2), 앞으로밀기=round(max(ov(Lp, -d, 0, Ra) for d in np.arange(0, slide+.01, 1)), 2), 내리기=round(max(ov(Lp, -slide, k, Ra) for k in range(0, 45, 2)), 2), 슬라이서가_채우면=round(ov(fil, 0, 0), 1))
def main():
    I = {}; P = dict(placed(I)); print(json.dumps({k: v for k, v in I.items()}, ensure_ascii=False)); S = {}
    for n, t in P.items(): S[n] = M.add(*[M.man(c) for c in t.split(only_watertight=False) if abs(c.volume) > 1]); print(n, t.bounds.round(2).tolist())
    p = VP.read(); D = M.design(p); FP, COL, plug, _ = M.fuselage(p, M.SRC); R = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 자리=I); body = M.add(*FP); legs = {k: v for k, v in S.items() if k.startswith('다리') and '레일' not in k}
    feet = {}
    for n, t in ((k, v) for k, v in P.items() if k in legs):
        for s, sd in ((1, '오른쪽'), (-1, '왼쪽')): v = t.vertices[t.vertices[:, 1]*s > 0]; i = v[:, 2].argmin(); feet[f'{n[3]} {sd}'] = [round(float(x), 2) for x in v[i]]
    R['발 가장 낮은 점'] = feet; z = [v[2] for v in feet.values()]; R['네 발 높이 차 mm'] = round(max(z)-min(z), 3); zg = min(z)
    ax = plug.bounding_box(); ax = (ax[2]+ax[5])/2; R['앞 프롭 축 z'] = round(ax, 2); R['앞 프롭 끝 ↔ 땅 mm (10 in)'] = round(ax-127-zg, 1)
    N = list(S); R['겹침 mm3 / 틈 mm'] = {}
    for i, a in enumerate(N):
        for b in N[i+1:]: R['겹침 mm3 / 틈 mm'][a+' ↔ '+b] = [round((S[a]^S[b]).volume(), 2), round(S[a].min_gap(S[b], 50), 2)]
        R['겹침 mm3 / 틈 mm'][a+' ↔ 몸통'] = [round((S[a]^body).volume(), 2), round(S[a].min_gap(body, 50), 2)]
    r = 9*25.4; zp = p['boomZ']+16.5+33.9; L = M.add(*legs.values()); pr = M.add(*[M.cyl((x, s*p['boomY'], -300), (x, s*p['boomY'], zp+1), 2*r) for x in p['liftX'] for s in (1, -1)])
    R['리프트 프롭'] = dict(원판높이=round(zp, 1), 다리꼭대기=round(L.bounding_box()[5], 1), 위에서본_다리까지_mm=round(L.min_gap(pr, 900), 1), 원판아래기둥과겹침mm3=round((L^pr).volume(), 2))
    tr = M.cyl((plug.bounding_box()[0]-60, 0, ax), (plug.bounding_box()[0], 0, ax), 254); R['앞 프롭 원판 ↔ 다리 틈'] = round(tr.min_gap(L, 900), 1)
    mv = {n: rail_fit(P[n], P['다리 레일 '+n[3]], I['slide']) for n in legs}      # 떼는 길: 앞으로 slide 만큼 밀고 아래로
    R['다리 받침 ↔ 레일 겹침 mm3 (단면으로)'] = mv; [R['겹침 mm3 / 틈 mm'].pop(f'다리 {s} 한 벌 ↔ 다리 레일 {s}') for s in '앞뒤']
    R['레일 나사 ↔ 타공판 격자 (페이지)'] = '레일 구멍 자리 '+str(np.round(I['holes'], 1).tolist())
    print(json.dumps({k: v for k, v in R.items() if k != '자리'}, ensure_ascii=False, indent=1))
    if len(sys.argv) > 1: pathlib.Path(sys.argv[1]).write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
