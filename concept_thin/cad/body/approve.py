"""승인한 부품 목록과 지금 부품을 대조 -> out/approved.json.  python approve.py (다르면 종료 코드 1)   |   python approve.py --승인 B1 B2 ... (눈과 검사로 확인한 뒤에만)
모든 부품의 그물 (out/*.npz), 그 부품이 든 STL, 판마다 3mf 의 sha256. 껍질 B1, B2, CR (과 CF) 은 살 지도도 둠: x 1 mm 마다 자른 단면을 y 10 mm 띠로 나눈 넓이, 위아래로 잰 두께 (6×5 mm 칸)"""
from body_lib import *; import hashlib, datetime, slice_all as SA
F_ = OUT/'approved.json'; MAPS = ('B1', 'B2', 'CR', 'CF'); base = lambda q: q.split('_')[0]; NAMES = sorted({base(n) for v in SA.PLATES.values() for n in v}); sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else '없음'
def state():
    P_ = {}; [P_.setdefault(base(n), []).append(n) for v in SA.PLATES.values() for n in v]
    return dict(parts={b: dict(npz=hashlib.sha256(b''.join(np.ascontiguousarray(v).tobytes() for v in (lambda z: [z[k] for k in sorted(z.files)])(np.load(OUT/f'{b}.npz')))).hexdigest(), **{f'stl {n}': sha(HERE/f'stl/{n}.stl') for n in sorted(P_[b])}) for b in NAMES}, plates={p: sha(HERE/f'3mf/{p}.3mf') for p in SA.PLATES})
def wmap(n):
    import walls; m = load(n); b = m.bounding_box(); X = np.arange(np.ceil(b[0])+.5, b[3], 1.); E = np.arange(-110, 111, 10.); T = np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, 0]]); q = m.transform(T); A = np.zeros((len(X), len(E)-1))
    for i, x in enumerate(X):
        c = q.slice(float(x)); A[i] = [(c^CrossSection.square((10., 400.)).translate((e, -100.))).area() for e in E[:-1]]
    r = walls.Ray(m); gx = np.arange(b[0]+3, b[3], 6.); gy = np.arange(b[1]+2.5, b[4], 5.); t = np.full((len(gx), len(gy), 2), -1.)
    for i, x in enumerate(gx):
        for j, y in enumerate(gy):
            w = r.walls((x, y, 200.), (0, 0, -1))
            if w: t[i, j] = [w[0][1]-w[0][0], w[-1][1]-w[-1][0]]
    return dict(X=X, A=A, gx=gx, gy=gy, t=t)
def mapdiff(n, new=None):      # 승인한 지도보다 살이 준 곳
    f = OUT/f'wallmap_{n}.npz'
    if not f.exists(): return ['지도 없음']
    a, b = np.load(f), new or wmap(n)
    if a['A'].shape != b['A'].shape or a['t'].shape != b['t'].shape: return ['크기가 바뀜']
    d = a['A']-b['A']; i = np.argwhere(d > np.maximum(.8, .06*a['A'])); u = a['t']-b['t']; j = np.argwhere((u > .12) & (a['t'] > 0)); o = [f"단면 x {a['X'][p]:g}, y {-110+10*q}~{-100+10*q}: {a['A'][p, q]:.1f} -> {b['A'][p, q]:.1f} mm2" for p, q in i[np.argsort(-d[tuple(i.T)])][:6]]
    return o+[f"두께 x {a['gx'][p]:.0f}, y {a['gy'][q]:.0f} {'위' if k == 0 else '아래'}: {a['t'][p, q, k]:.2f} -> {max(b['t'][p, q, k], 0):.2f}" for p, q, k in j[np.argsort(-u[tuple(j.T)])][:6]]+([f'모두 {len(i)}+{len(j)} 자리'] if len(i)+len(j) else [])
def bad(maps=True):
    if not F_.exists(): return ['승인 목록이 없음']
    J, S = json.load(open(F_, encoding='utf8')), state(); o = []
    for b, v in S['parts'].items():
        k = [q for q, h in v.items() if J['parts'].get(b, {}).get(q) != h]
        if k: o.append(f'{b}: 승인한 것과 다름 ({", ".join(k)})'+(' / '+' / '.join(mapdiff(b)[:3]) if maps and b in MAPS and 'npz' in k else ''))
    return o+[f'판 {p}: 승인한 3mf 와 다름' for p, h in S['plates'].items() if J['plates'].get(p) != h]
if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == '--승인':
        J = json.load(open(F_, encoding='utf8')) if F_.exists() else dict(parts={}, plates={}); S = state(); K = a[1:]; assert K and all(k in NAMES for k in K), '부품 이름을 적을 것'
        for b in K:
            if b in MAPS: m = wmap(b); t = m['t']; print(b, '살이 준 곳:', mapdiff(b, m), '| 가장 얇은 두께', round(float(t[t > .02].min()), 2), '| 0.9 보다 얇은 칸', int(((t > 0) & (t < .9)).sum()), '/', int((t > 0).sum())); np.savez_compressed(OUT/f'wallmap_{b}.npz', **m)
            J['parts'][b] = S['parts'][b]
        for p, v in SA.PLATES.items():
            if all(J['parts'].get(base(n)) == S['parts'][base(n)] for n in v): J['plates'][p] = S['plates'][p]      # 판 위의 부품이 모두 승인된 판만
        J['made'] = datetime.datetime.now().isoformat(timespec='seconds'); json.dump(J, open(F_, 'w', encoding='utf8'), ensure_ascii=False, indent=1); print('승인', K)
    B_ = bad(); [print('!!', q) for q in B_]; print('승인한 것과 같음' if not B_ else f'{len(B_)} 개 다름'); sys.exit(bool(B_))
