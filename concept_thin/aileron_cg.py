"""풀린 출력판 05 (4_에일러론.3mf) 의 G-code 로 에일러론 무게와 경첩 뒤 무게중심, 그물 단면으로 비틀림 강성을 셈. 잰 것 아님. python aileron_cg.py -> aileron_cg.json (테두리 뺌)"""
import re, json, zipfile, hashlib, datetime, pathlib, numpy as np, trimesh
from shapely.geometry import Polygon
H = pathlib.Path(__file__).resolve().parent; W = H/'cad/wingtail'; F3 = W/'3mf/4_에일러론.3mf'; Z = zipfile.ZipFile(F3); raw = Z.read('Metadata/plate_1.gcode'); g = raw.decode('utf8', 'ignore').split('\n'); BX = json.loads(Z.read('Metadata/plate_1.json'))['bbox_objects']; nm = [o['name'] for o in BX]
IT = [np.array([float(v) for v in t.split()]).reshape(4, 3) for t in re.findall(r'<item[^>]*transform="([^"]*)"', Z.read('3D/3dmodel.model').decode())]; A, GJ, BB = {}, {}, {}; O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), file_sha256=hashlib.sha256(F3.read_bytes()).hexdigest()[:8], gcode_md5=hashlib.md5(raw).hexdigest())
for n, it in zip(nm, IT):
    m = trimesh.load(W/f'stl/{n}.stl'); BB[n] = m.bounds; q, T = [], []
    for z in np.arange(3, m.bounds[1][2]-3, 1.7):
        s = m.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1]); D = [c[:, :2] for c in s.discrete if len(c) > 3]; big = max((Polygon(c) for c in D), key=lambda p: p.area); T.append((z, big.buffer(-.21).area*1e-6, big.buffer(-.21).length*1e-3, *big.centroid.coords[0]))
        q += [(z, *(c.min(0)+np.ptp(c, axis=0)/2)) for c in D if len(c) > 8 and np.all(abs(np.ptp(c, axis=0)-2.4) < .06)]
    q, T = np.array(q), np.array(T); f = [np.polyfit(q[:, 0], q[:, k], 1) for k in (1, 2)]; hp = lambda z, f=f: np.c_[np.polyval(f[0], z), np.polyval(f[1], z)]; v = (T[:, 3:5]-hp(T[:, 0])).mean(0); aft = v/np.linalg.norm(v); A[n] = (it, hp, aft); GJ[n] = T; O[n] = dict(holes=len(q), fit_mm=round(float(np.abs(q[:, 1:]-hp(q[:, 0])).max()), 3))
S, first = {}, {}; P = np.zeros(3); cur = None; feat = ''; k = np.pi/4*1.75**2*1.26e-3
for l in g:
    if l.startswith('; start printing object'): cur = l.split(':')[1].strip()
    elif l.startswith('; stop printing object'): cur = None
    elif l.startswith('; FEATURE:'): feat = l[11:].strip()
    elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
        d = {a: float(b) for a, b in re.findall(r'([XYZE])(-?\d*\.?\d+)', l.split(';')[0])}; Q = np.array([d.get(c, P[i]) for i, c in enumerate('XYZ')])
        if cur and d.get('E', 0) > 0 and ('X' in d or 'Y' in d):
            if Q[2] < .25: first.setdefault(cur, []).append(Q[:2])
            if feat != 'Brim': S.setdefault(cur, []).append((d['E']*k, *((P+Q)/2)))
        P = Q
mid = {c: (np.min(v, 0)+np.max(v, 0))/2 for c, v in first.items()}; ID = {o['name']: min(mid, key=lambda c: np.hypot(*(mid[c]-(np.array(o['bbox'][:2])+o['bbox'][2:])/2))) for o in BX}; assert len(set(ID.values())) == len(BX); S = {n: S[c] for n, c in ID.items()}
for n in nm: a = np.array(S[n]); it, hp, aft = A[n]; R2 = it[:2, :2]; d = ((a[:, 1:3]-it[3, :2])@R2.T-hp(a[:, 3]))@aft; O[n].update(turn=R2.round(2).tolist(), g=round(a[:, 0].sum(), 2), cg_mm=round(float((a[:, 0]*d).sum()/a[:, 0].sum()), 2), fore=round(float(d.min()), 1), aft_max=round(float(d.max()), 1))
w = lambda q: (round(sum(m for m, _ in q), 2), round(sum(m*x for m, x in q)/sum(m for m, _ in q), 2))
for s in 'RL': a = [(O[f'A{i}_{s}']['g'], O[f'A{i}_{s}']['cg_mm']) for i in (1, 2)]; O[s] = dict(printed=w(a), with_horn=w(a+[(.75, 8.), (.6, 8.), (.24, 11.), (.5, 15.)]))      # 혼, 나사, 맞춤봉, 풀: 어림
# 비틀림: A1 은 y 760 (z 0) 에서 안쪽으로, A2 는 760 에서 바깥으로 (z = |y - 760|). 서보 (혼) y 624, 바깥 끝 955. 누름 0.2 kg, 35 mm
Y = np.r_[760-GJ['A1_R'][::-1, 0], 760+GJ['A2_R'][:, 0]]; a_, p_ = (np.r_[GJ['A1_R'][::-1, k_], GJ['A2_R'][:, k_]] for k_ in (1, 2)); M = .2*9.81*.035**2*1e3
for t, G in ((.42, .95), (.5, .95), (.42, .7)): gj = 4*a_**2*t*1e-3/p_*G*1e9; yy = np.linspace(624, 955, 400); c = np.trapezoid(1/np.interp(yy, Y, gj), yy*1e-3); O[f'벽 {t}, G {G}'] = dict(GJ_624=round(float(np.interp(624, Y, gj)), 2), GJ_955=round(float(np.interp(955, Y, gj)), 2), GJ_mean=round(float(.331/c), 2), press_mm_twist_only=round(float(M*c), 2), c=round(float(c), 3))
json.dump(O, open(H/'aileron_cg.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(json.dumps(O, ensure_ascii=False))
for y0 in (624, 760): yy = np.linspace(y0, 955, 400); print('서보 자리', y0, [round(float(np.trapezoid(1/np.interp(yy, Y, 4*a_**2*t*1e-3/p_*.95e9), yy*1e-3)), 3) for t in (.42, .5)])
for y1 in (790, 955): yy = np.linspace(624, y1, 400); print('혼에서', y1, '까지 비틀림만, 누름 mm', [round(float(M*np.trapezoid(1/np.interp(yy, Y, 4*a_**2*t*1e-3/p_*G*1e9), yy*1e-3)), 2) for t, G in ((.42, .95), (.5, .95), (.42, .7))])
