"""안쪽 스파 y 450 과 495 의 무게 차이 (한 대, 양쪽 날개 + 허브 쪽 띠, 단면 계산) -> out/spar_mass.json. python spar_mass.py"""
import json, numpy as np; from seat_beam import G, HERE
from shapely.geometry import Polygon, box
R = 1.24e-3; HOLE = np.pi*10.2**2; RING = np.pi*(12.7**2-10.2**2); FILL = .05
def poly(y):
    x0, c, q = G.at(y)[:3]; u, l = G.foil(y, q); x = x0+G.U*c; return Polygon(np.r_[np.c_[x, u*c], np.c_[x[::-1], l[::-1]*c]]).buffer(0)
P = poly(412.5); pad = P.intersection(box(265, -99, 299, 99)); skin = lambda t: P.difference(P.buffer(-t)).difference(pad).area*3*R     # 3 mm 띠, 꽉 찬 패드와 겹친 곳 뺌
tip = lambda y, L: (poly(y).intersection(box(190, -99, 224, 99)).area-HOLE-RING)*L*R*(1-FILL)
band = lambda t: 2*(skin(t)-skin(.5))+2*(skin(max(t, 1.85))-skin(1.85))          # 날개 벽 0.5, 허브 벽 1.85 에 더해지는 몫
short = band(4.1)+2*tip(450, 6); tube = 90*np.pi/4*(20**2-16**2)*1.553e-3; bore = 2*45*R*(np.pi*20.9*.5-HOLE*FILL)
o = {'짧은 스파: 띠 4.1 네 면 + 끝 패드 6 mm (g)': short, '긴 스파: 관': tube, '긴 스파: 구멍 벽': bore}
for n, b, L in (('띠 없음, 패드 없음 (불합격)', 0, 0), ('띠 3, 패드 6 mm (불합격)', 3., 6), ('띠 3, 패드 24 mm (합격)', 3., 24)): o['긴 - 짧은, '+n] = tube+bore+(band(b) if b else 0)+2*tip(495, L)-short
o = {k: round(float(v), 1) for k, v in o.items()}; print(o); (HERE/'out/spar_mass.json').write_text(json.dumps(o, ensure_ascii=False, indent=1), encoding='utf8')
