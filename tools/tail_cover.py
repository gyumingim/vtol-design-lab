"""12-25 꼬리 덮개 (힘을 안 받는 겉 덮개 2개, 꼬리 모양 다듬기). 비행기 자리 (페이지 좌표).
50 = 꼬리관 덮개: 몸통 끝 Ø26 에서 가운데 블록 Ø40 까지 한 줄로 서서히 커지는 얇은 통 (꼬리관에 먼저 끼우고 블록을 붙임).
51 = 꼬리 끝 마무리: 블록 뒤 납작한 면 (x 935) 을 뒤로 뾰족하게. 손으로 끼우고 투명 테이프, 보관할 때 뺌 (보관통 길이 여유 17 mm).
강도 계산에 안 들어감 (블록·관·몸통 모양 그대로)."""
import math, numpy as np, manifold3d as m3, make_v3 as M, vtail as V
C = dict(x0=630.2, x1=846.0, xs=690.0, r0=13.0, r1=20.4, t=0.5,      # 통: 앞 끝, 뒤 끝 (판 앞전 850 앞), 커지기 시작, 반지름, 벽
         tip=978.0, te=986.0, lip=8.0, w=39.7)                          # 끝 마무리: 원뿔 끝, 날개꼴 뒤 끝, 겹쳐 끼우는 길이, 판 쪽 끝 (이음면 40)
ZT = V.VT['ZT']
def r_out(x): s = np.clip((np.asarray(x, float)-C['xs'])/(C['x1']-C['xs']), 0, 1); return C['r0']+(C['r1']-C['r0'])*(1-np.cos(math.pi*s))/2
def rev(pts):      # (x, r) 닫힌 모양 → x 축 (꼬리관 축) 둘레로 돌림
    a = m3.CrossSection([pts], m3.FillRule.NonZero) if m3.CrossSection([pts]).area() > 0 else m3.CrossSection([pts[::-1]])
    return m3.Manifold.revolve(a, 96).transform(np.array([[0, 0, 1, 0], [1, 0, 0, 0], [0, 1, 0, ZT]], float))      # revolve: (r, h) → h 축이 z
def sleeve():
    xs = np.unique(np.r_[C['x0'], np.linspace(C['xs'], C['x1'], 40)]); r = r_out(xs)
    S = rev([(a, b) for a, b in zip(r, xs)]+[(a-C['t'], b) for a, b in zip(r[::-1], xs[::-1])])
    x0, ri = C['x0'], C['r0']-.3; rib = M.hull(M.box(x0, x0+8, -.5, .5, ri-.4, ri), M.box(x0, x0+5, -.5, .5, 11.15, ri), M.box(x0, x0+8+1.5, -.5, .5, ri-.05, ri))      # 앞 끝을 관 가운데로 잡는 살 4개 (45도, 서포트 없이)
    return M.add(S, *[rib.rotate([a, 0, 0]).translate([0, 0, ZT]) for a in (0, 90, 180, 270)])
def _solid(o):      # o = 겉에서 바깥으로 띄움 (mm)
    xb = V.VT['xB1']; w1 = C['w']+min(o, 0); cs = V.foil(x0=xb-20, x1=C['te']).offset(o, m3.JoinType.Miter, 3.0) if o else V.foil(x0=xb-20, x1=C['te'])
    f = V.ext(cs, 0, w1); cone = rev([(0, xb-20), (9.0+o, xb-20), (9.0+o, xb), (max(.9+o, .02), C['tip']+min(o, 0)), (0, C['tip']+min(o, 0))])
    return M.add(V.place(f, 1), V.place(f, -1), cone)
def tip():
    xb = V.VT['xB1']; t = C['t']; core = (_solid(0)-_solid(-t)) ^ M.box(xb+.1, 1100, -90, 90, 0, 150)
    f = lambda o, a, b: V.foil(x0=a, x1=b).offset(o, m3.JoinType.Miter, 3.0) ^ m3.CrossSection.square([b-a, 60]).translate([a, -30])      # 날개꼴 둘레 띠: 앞은 블록 위로 겹쳐 끼우고 (틈 0.15), 뒤 2 mm 는 덮개에 붙음
    ring = V.ext(f(.15+t, xb-C['lip'], xb+2.1)-f(.15, xb-C['lip']-1, xb+.13)-f(-t+.07, xb+.1, xb+3), 22.0, C['w']-.05)
    return max(M.add(core, V.place(ring, 1), V.place(ring, -1)).decompose(), key=lambda q: q.volume())
def parts(): return {'50_꼬리관_덮개': sleeve(), '51_꼬리끝_마무리': tip()}
