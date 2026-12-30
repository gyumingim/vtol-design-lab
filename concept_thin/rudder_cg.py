"""풀린 출력판 6_러더베이터.3mf 의 G-code 로 러더베이터 무게와 경첩 뒤 무게중심 셈. 잰 것 아님. python rudder_cg.py -> rudder_cg.json (테두리 (브림) 는 뺌)"""
import re, json, zipfile, hashlib, datetime, pathlib, numpy as np, trimesh
H = pathlib.Path(__file__).resolve().parent; W = H/'cad/wingtail'; T_ = json.load(open(W/'params.json', encoding='utf8'))['tail']; f = W/'3mf/6_러더베이터.3mf'; Z = zipfile.ZipFile(f); raw = Z.read('Metadata/plate_1.gcode'); g = raw.decode('utf8', 'ignore').split('\n')
hx = lambda w: T_['xr']+(T_['xt']-T_['xr'])*w/T_['b']+T_['hinge_u']*(T_['cr']+(T_['ct']-T_['cr'])*w/T_['b']); SL = (hx(360)-hx(0))/360; COS = 1/np.hypot(1, SL)
box = json.loads(Z.read('Metadata/plate_1.json'))['bbox_objects']; nm = [o['name'] for o in box]; items = [tuple(float(v) for v in t.split()[9:12]) for t in re.findall(r'<item[^>]*transform="([^"]*)"', Z.read('3D/3dmodel.model').decode())]
A = {}      # 이름 -> 출력판 x 에서 경첩까지: 경첩 봉 구멍을 그물에서 찾음
for n, it in zip(nm, items):
    m = trimesh.load(W/f'stl/{n}.stl'); sg = 1 if n[1] == '2' else -1; q = []
    for z in np.arange(12, 150, 1.7):
        s = m.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1])
        for c in (s.discrete if s else []):
            r = np.ptp(c[:, :2], axis=0)
            if len(c) > 8 and abs(r[0]-2.4) < .06 and abs(r[1]-2.4) < .06 and c[:, 0].mean() < 0: q.append((c[:, 0].min()+r[0]/2-sg*SL*z, c[:, 1].min()+r[1]/2, z))
    q = np.array(q); assert len(q) > 5, (n, len(q)); A[n] = (float(np.median(q[:, 0])), sg, float(np.ptp(q[:, 0])), len(q), it, float(np.median(q[:, 1])))
P = np.zeros(3); cur = feat = None; S = {n: [] for n in nm}; k = np.pi/4*1.75**2*1.26e-3
for l in g:
    if l.startswith('; start printing object'): cur = '?'
    elif l.startswith('; stop printing object'): cur = None
    elif l.startswith('; FEATURE:'): feat = l[11:].strip()
    elif l[:3] in ('G1 ', 'G0 ', 'G2 ', 'G3 '):
        d = {a: float(b) for a, b in re.findall(r'([XYZE])(-?\d*\.?\d+)', l.split(';')[0])}; Q = np.array([d.get(c, P[i]) for i, c in enumerate('XYZ')])
        if cur and d.get('E', 0) > 0 and ('X' in d or 'Y' in d) and feat != 'Brim':
            c = (P+Q)/2; n = min(nm, key=lambda n: max(abs(c[0]-A[n][4][0])/30, abs(c[1]-A[n][4][1])/12)); S[n].append((d['E']*k, *c))
        P = Q
O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), gcode_md5=hashlib.md5(raw).hexdigest())
for n in nm:
    a = np.array(S[n]); xh, sg, sp, cnt, it, yh = A[n]; d = (a[:, 1]-it[0]-xh-sg*SL*a[:, 3])*COS; O[n] = dict(g=round(a[:, 0].sum(), 2), cg_mm=round(float((a[:, 0]*d).sum()/a[:, 0].sum()), 2), aft_max=round(float(d.max()), 1), fore=round(float(d.min()), 1), holes=cnt, axis_spread=round(sp, 3))
EX = dict(혼=(.75, 8.), 나사=(.6, 8.), 맞춤봉=(.24, 11.), 풀=(.5, 15.))      # g, 경첩 뒤 mm. 나사·풀 무게와 자리는 어림
for s in 'RL':
    a = [(O[f'D{i}_{s}']['g'], O[f'D{i}_{s}']['cg_mm']) for i in (1, 2)]; w = lambda q: (round(sum(m for m, _ in q), 2), round(sum(m*x for m, x in q)/sum(m for m, _ in q), 2)); O[s] = dict(printed=w(a), with_horn=w(a+list(EX.values())), paint_1g_at_30mm=w(a+list(EX.values())+[(1., 30.)]))
json.dump(O, open(H/'rudder_cg.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(json.dumps(O, ensure_ascii=False))
