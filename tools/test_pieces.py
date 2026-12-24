"""먼저 뽑는 시험 조각 (make_v3.main 이 부름). 1 = 뒤 뚜껑 나사 자리 (가장 기운 곳, 뚜껑 + 몸통 토막), 2 = 카본관 맞춤 (Ø20 구멍 3개, Ø14 미끄럼 구멍 3개).
3 = 다리 모서리 이음은 진짜 부품 08 + 36 을 하나씩 뽑음 (따로 만들지 않음). 뽑는 방향은 진짜 부품과 같음."""
import math, make_v3 as M, legs2 as L
D20, D14 = (20.1, 20.2, 20.3), (14.3, 14.4, 14.5)      # 가운데 값 = 07·08 에 쓴 값
def tilt(outer, x, y): return abs(math.degrees(math.atan((M._ztop(outer, x+3, y)-M._ztop(outer, x-3, y))/6)))
def lid_spot(p, src, body3, lid):
    o = M._outer(src); x, y = max((q for q in M.HATCH['scr'] if M.BCUT[2]+12 < q[0]), key=lambda q: tilt(o, *q) if q[0] < 350 else 0); big = lambda m: max(m.decompose(), key=lambda c: c.volume())
    return (x, y, tilt(o, x, y)), big(lid ^ M.box(x-13, x+13, y-13, y+30, 30, 120)), big(body3 ^ M.box(x-13, x+13, y-13, y+30, 45, 120))
def tubes():      # 위 (+z) 로 갈수록 홈 (표시) 이 1, 2, 3 개. 08 처럼 눕힌 구멍 (지붕 45도)
    H, y0 = 12., 0.; o = []; x = 0.
    for ds in (D20, D14):
        for i, d in enumerate(ds):
            w = d+6.4; c = (x+w/2, d/2+3.); b = M.box(x, x+w+.01, 0, H, 0, d+6.4); b -= L.hbore((c[0], -1, c[1]), (c[0], H+1, c[1]), d, (0, 0, 1.)); b -= M.add(*[M.box(c[0]-2.4*i/1+4.8*j-.6, c[0]-2.4*i+4.8*j+.6, -1, H+1, d+5.4, d+9) for j in range(i+1)]); o.append(b); x += w
    return M.add(*o)
def save_all(dst, p, src, body3, lid):
    info, a, b = lid_spot(p, src, body3, lid); M.save(a, dst/'40_시험1_뚜껑_PLA.stl', [[0, 0, 1], [1, 0, 0], [0, 1, 0]]); M.save(b, dst/'40_시험1_몸통_PLA.stl', M.DN_X)
    import numpy as np; M.save(tubes(), dst/'40_시험2_카본관맞춤_PLA.stl', np.eye(3)); print('시험 조각 1 = 나사 자리 x %.1f y %.1f, 기울기 %.1f 도' % info); return info
