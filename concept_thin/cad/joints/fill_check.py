"""슬라이스 결과의 보강 확인 -> out/fill.json: 부분 보강 (마디·세움판·나사 기둥…) 자리가 실제로 채워진 비율, 공중에서 시작하는 벽 길이.
한 층씩 읽고 버림 (메모리 1 GB 아래). python ../runjob.py 14 fill_check.py [판 이름 일부]"""
import sys, json, pickle, re, zipfile, numpy as np, trimesh, collections
from scipy.spatial import cKDTree
import io, pathlib; HERE = pathlib.Path(__file__).resolve().parent
def arcs(x, y, a, b, i, j, cw):
    cx, cy = x+i, y+j; r = np.hypot(i, j); t0, t1 = np.arctan2(y-cy, x-cx), np.arctan2(b-cy, a-cx); d = (t0-t1) % (2*np.pi) if cw else (t1-t0) % (2*np.pi); d = d or 2*np.pi; n = max(2, int(d*r/.5)); t = t0+(-1 if cw else 1)*np.linspace(0, d, n+1); return np.c_[cx+r*np.cos(t), cy+r*np.sin(t)]
def gcode(pl):      # 한 줄씩: (z, 종류, 부품, 점들)
    x = y = z = 0.; feat, ob = '', 0
    for l in io.TextIOWrapper(zipfile.ZipFile(HERE/f'out/slice/{pl}.3mf').open('Metadata/plate_1.gcode'), 'utf8', errors='replace'):      # 한 줄씩 (메모리 아낌)
        l = l.rstrip()
        if l.startswith('; FEATURE:'): feat = l[10:].strip()
        elif l.startswith('; Z_HEIGHT:'): z = float(l.split(':')[1])
        elif l.startswith('; start printing object'): ob = int(l.rsplit(':', 1)[1])
        elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
            d = {t[0]: float(t[1:]) for t in l.split(';')[0].split()[1:] if re.fullmatch(r'[XYIJE]-?[\d.]+', t)}; a, b = d.get('X', x), d.get('Y', y)
            if d.get('E', 0) > 0 and ((a, b) != (x, y) or 'I' in d): yield z, feat, ob, arcs(x, y, a, b, d.get('I', 0), d.get('J', 0), l[1] == '2') if l[1] in '23' else np.array([[x, y], [a, b]])
            x, y = a, b
import slice_all as S; from slice_all import mm; from matplotlib.path import Path
F = HERE/'out/fill.json'; J = json.load(open(F, encoding='utf8')) if F.exists() else {}; pat = sys.argv[1] if len(sys.argv) > 1 else ''; MO = {f.stem: pickle.load(open(f, 'rb')).get('mods', []) for f in [*(HERE/'out').glob('C*.pkl'), *(HERE/'out').glob('SPAR_*.pkl'), *(HERE/'out').glob('JIG_*.pkl')]}; WL = ('Outer wall', 'Overhang wall', 'Floating vertical shell')
OFFSET = (128., 126.)
def dens(q):
    d = np.linalg.norm(np.diff(q, axis=0), axis=1); return np.vstack([a+(b-a)*np.linspace(0, 1, max(2, int(l/.25)+1))[:, None] for a, b, l in zip(q[:-1], q[1:], d)]).astype(np.float32)
for pl in S.PLATES:
    if pat not in pl or not (HERE/f'out/slice/{pl}.3mf').exists(): continue
    OFF = {}; names = [n for n, _ in S.PLATES[pl]]; T = {n: trimesh.load(HERE/f'stl/{n}.stl') for n in names}; pos = S.pack([(n, T[n], c) for n, c in S.PLATES[pl]]); idn = {int(a): b for a, b in re.findall(r'identify_id="(\d+)" name="([^"]+)"', zipfile.ZipFile(HERE/f'3mf/{pl}.3mf').read('Metadata/slice_info.config').decode())}
    idn = {a: b for a, b in idn.items() if a == min(i for i, q in idn.items() if q == b)}      # 같은 부품 여러 개면 하나만
    mods = {n: [(a, trimesh.Trimesh(b, c, process=False), k) for a, b, c, k in MO.get(n, [])] for n in names}; TM_ = {n: mm(T[n].vertices, T[n].faces) for n in names}; MM = {(n, a): mm(m.vertices, m.faces) for n in names for a, m, _ in mods[n]}; hit = collections.defaultdict(lambda: [0, 0, 1., 0.]); prev, U, bad = {}, [], []
    for n in names:
        for i, (a, m, k) in enumerate(mods[n]):      # 뒤가 이김: 성긴 것이 꽉 찬 것 뒤에 겹치면 잘못
            bad += [f'{n}: {b} ({k2}) 가 {a} 를 덮음' for b, m2, k2 in mods[n][i+1:] if k in ('solid', 'ring') and k2 in ('sparse', 'mid', 'dense', 'half') and np.all(m.bounds[0] < m2.bounds[1]) and np.all(m2.bounds[0] < m.bounds[1])]
    def flush(z, L, li):
        for n, seg in L.items():
            A = np.vstack([p for p, _ in seg]); tr = cKDTree(A); w = [p for p, f in seg if f in WL]
            if n in prev and w:
                w = np.vstack(w); d = prev[n].query(w)[0]; l = float((d > .45).sum()*.25)
                if l > 8: U.append(dict(part=n, z=z, mm=round(l, 1), gap=round(float(d.max()), 1)))
            prev[n] = tr
            if li % 5: continue
            r = pos[names.index(n)][2]; sec = TM_[n].slice(z-.1); V = np.vstack([np.asarray(v) for v in sec.to_polygons()]); V = np.c_[-V[:, 1], V[:, 0]] if r else V; w = np.vstack([p for p, f in seg if f in WL]); cx, cy = (w.min(0)+w.max(0)-V.min(0)-V.max(0))/2      # 층 파일은 판 위치와 2 mm 어긋남 -> 겉벽으로 맞춤
            if np.abs(np.ptp(V, axis=0)-np.ptp(w, axis=0)-.5).max() < .3: OFF[n] = (cx, cy)
            elif n in OFF or solo: cx, cy = OFF.get(n, OFFSET)      # 뾰족한 끝 (뒷전) 은 벽이 덜 가서 겉벽 크기로 못 맞춤: 어긋남은 일정하므로 맞은 층의 값, 하나짜리 판은 판 가운데 (128, 126)
            else: pass      # 어림값 그대로
            for a, m, k in mods[n]:
                lo, hi = m.bounds
                if k not in ('solid', 'ring') or not max(lo[2], 0)+.3 < z < min(hi[2], T[n].bounds[1][2])-.3: continue
                X = sec^MM[n, a].slice(z-.1); c = [np.asarray(v) for v in X.to_polygons()]
                if not c: continue
                g = np.stack(np.meshgrid(np.arange(lo[0], hi[0], .4), np.arange(lo[1], hi[1], .4)), -1).reshape(-1, 2); P = g[sum(Path(v).contains_points(g).astype(int) for v in c) % 2 == 1]
                if len(P) < 5: continue
                q = np.c_[-P[:, 1], P[:, 0]] if r else P[:, :2]; h = tr.query(q+[cx, cy])[0] < .33; e = hit[n, a, k]; e[0] += int(h.sum()); e[1] += len(h)
                if h.mean() < e[2]: e[2], e[3] = float(h.mean()), z
    solo = names[0] if len(idn) == 1 else None      # 부품이 하나뿐인 판은 층 파일에 부품 번호가 없음
    z0, L, li = None, collections.defaultdict(list), 0
    for z, f, o, q in gcode(pl):
        if z != z0: flush(z0, L, li) if L else None; L = collections.defaultdict(list); z0 = z; li += 1
        if f not in ('Brim', 'Custom', 'Skirt') and (solo or o in idn): L[solo or idn[o]].append((dens(q), f))
    flush(z0, L, li); J[pl] = dict(order_bad=bad, fill=[dict(part=n, mod=a, kind=k, fill=round(e[0]/e[1], 3), worst=[round(e[2], 2), round(e[3], 1)]) for (n, a, k), e in hit.items()], midair=sorted(U, key=lambda u: -u['mm'])[:30]); F.write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8')
    assert hit, f'{pl}: 아무것도 못 읽음'
    print(pl, '맞춤', {k: np.round(v, 2).tolist() for k, v in OFF.items()}, '순서 잘못', bad); [print('  ', q) for q in sorted(J[pl]['fill'], key=lambda q: q['fill'])[:6]]; [print('  공중 벽', u) for u in J[pl]['midair'][:8]]; sys.stdout.flush()
