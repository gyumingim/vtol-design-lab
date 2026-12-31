"""재단 도면 (dxf/) 을 다시 읽어 입체 CAD (keel.solids, 배치 담당 iface.json) 와 구멍 하나씩 견줌. python keel_check.py -> out/keel_check.json, 다르면 종료 코드 1"""
import keel as KL, json, datetime, numpy as np; from body_lib import *; C_ = CrossSection
def read(f):
    t = f.read_text().split('\n'); g = [(int(t[i]), t[i+1].strip()) for i in range(0, len(t)-1, 2)]; H, P, cur, i = [], [], None, 0; ly = ''
    note = [v for c, v in g if c == 1]
    while i < len(g):
        c, v = g[i]
        if c == 0:
            e = {}; j = i+1
            while j < len(g) and g[j][0] != 0: e.setdefault(g[j][0], g[j][1]); j += 1
            if v == 'CIRCLE': H.append((e[8], float(e[10]), float(e[20]), 2*float(e[40])))
            if v == 'POLYLINE': cur = []; ly = e[8]
            if v == 'VERTEX': cur.append((float(e[10]), float(e[20])))
            if v == 'SEQEND' and ly == 'CUT': P.append(np.array(cur))
            i = j
        else: i += 1
    return H, P, note
area = lambda p: .5*np.sum(p[:, 0]*np.roll(p[:, 1], -1)-np.roll(p[:, 0], -1)*p[:, 1])
R = {}; bad = 0; S = KL.solids(); shp = KL.shapes()
for n, (c, H, th, k, y0) in shp.items():
    h_, P, note = read(KL.O_/f'{n}.dxf'); rows = []; sol = S[n]; bb = sol.bounding_box(); cut = sol.transform(np.array([[1, 0, 0, 0], [0, 0, 1., 0], [0, -1, 0, 0]], float)).slice(-(bb[1]+bb[4])/2)
    big = max(P, key=lambda p: abs(area(p))); own = C_([p if area(p) > 0 else p[::-1] for p in [big]])
    for p in P:
        if p is not big: own = own-C_([p if area(p) > 0 else p[::-1]])
    for ly, x, z, d in h_:
        own = own-C_.circle(d/2, 64).translate((x, z)); hit = cut^C_.circle(d/2*.98, 64).translate((x, z)); ring = (C_.circle(d/2+.6, 64)-C_.circle(d/2+.05, 64)).translate((x, z)); wall = (cut^ring).area()/ring.area(); ok = hit.area() < .02; rows.append(dict(x=x, z=z, d=d, 층=ly, 입체에_뚫림=ok, 둘레_살=round(wall, 2))); bad += not ok
    miss = [h['k'] for h in KL.IF['keel']['holes'] if n == '옆판_2.0' and not any(abs(x-h['x']) < .01 and abs(z-h['z']) < .01 and abs(d-h['d']) < .01 for _, x, z, d in h_)] if n == '옆판_2.0' else []; dif = ((own-cut).area()+(cut-own).area()); bad += len(miss)+(dif > 1.)+(not any('DO NOT ORDER' in q for q in note)); R[n] = dict(구멍수=len(h_), 빠진_구멍=miss, 겉선_차이_mm2=round(dif, 2), 주문금지_글=any('DO NOT ORDER' in q for q in note), 구멍=rows); print(n, len(h_), '빠짐', miss, '차이 mm2', round(dif, 2), '안 뚫린 것', [r for r in rows if not r['입체에_뚫림']], '가장 얇은 둘레', min([r['둘레_살'] for r in rows], default=1), R[n]['주문금지_글'])
FT = json.load(open(HERE/'params.json', encoding='utf8'))['legs']['bolt']['feet']; side = read(KL.O_/'옆판_2.0.dxf')[0]      # 알루미늄 L 발 (따로 적힌 params.json) 의 M3 자리가 옆판에 있는가
foot = {k: min(np.hypot(x-v[2][0], z-v[2][1]) for _, x, z, d in side if abs(d-3.4) < .01) for k, v in FT.items()}; bad += int(sum(v > .05 for v in foot.values())); print('L 발 구멍과 옆판 구멍의 어긋남 mm', {k: round(float(v), 3) for k, v in foot.items()})
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), iface=json.load(open(HERE.parent/'iface.json', encoding='utf8')).get('made'), 문제=bad, L발_어긋남={k: round(float(v), 3) for k, v in foot.items()}, 판=R), open(OUT/'keel_check.json', 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1); print('문제', bad); raise SystemExit(bad > 0)
