"""뿌리 핀 먼 받침 (C2) 시편 세 개: 진짜 날개에서 잘라 온 모양 + 발. 구멍 지름만 -0.1 / 0 / +0.1. python make_coupon.py -> CP_C2_M, _0, _P
체중계 틀에서 B8R 시편 (몸통 담당) 과 짝을 이뤄 진짜 핀을 받치고 y 115 (리브 자리) 를 누름. 위아래를 뒤집으면 반대 방향."""
from jwing import *; from make_wing import seat, ramp, PX, PZ, RELY, DN, UP; W, Q, F = C['wing'], C['coupon'], C['fit']; f0, f1, f2, f3 = Q['foot']; CY = lambda a, b, d, e=None: cyl((PX, a, PZ), (PX, b, PZ), d, e)
def feet(y0, y1, h): return box((f0, y0, PZ-h), (f1, y1, PZ+h))+box((f2, y0, PZ-h), (f3, y1, PZ+h))
def c2(dd):
    y0, y1 = Q['y']; S = W['pin_seat']; O = brep(loft(Y2), .015, .08); B = W['far_box']; blk = ramp()+box((B[0], B[2], 0), (B[1], B[3], 200))+CY(155, B[2]+.1, 17.)+box((f0, Q['web'][0], 0), (f3, Q['web'][1], 200)); inn = brep(loft(Y2), .015, .08)
    IN = [Polygon_in(y) for y in (y0, y1)]; core = m3.Manifold.hull_points(np.vstack([np.c_[p[:, 0], np.full(len(p), y), p[:, 1]] for p, y in zip(IN, (y0-.01, y1+.01))])); solid = (O^(blk+(box((f0, y0, 0), (f3, y1, 200))-core)))^box((f0, y0, 0), (f3, y1, 200))
    return one(solid+feet(*Q['foot_y'], Q['h'])-CY(150, RELY[1]+.02, 15.)-add(*[CY(a, b, d, e) for a, b, d, e in seat(*S, dd)])-CY(S[1]-.02, 260, 15.), 30)
def Polygon_in(y):      # 껍질 1.0 안쪽 단면, 발 사이 (거의 볼록)
    from shapely.geometry import Polygon, box as sb; p, q = wsec(y); return np.array(Polygon(np.vstack([p[:, [0, 2]], q[::-1][:, [0, 2]]])).buffer(-1.).intersection(sb(f0-1, 0, f3+1, 200)).exterior.coords)[:-1]
if __name__ == '__main__':      # 이름 끝 M / 0 / P = 구멍 지름 -0.1 / 그대로 / +0.1
    for n, dd in (('M', -.1), ('0', 0.), ('P', .1)): m = c2(dd); save(f'CP_C2_{n}', m, UP, [('a', box((-900,)*3, (900,)*3)-feet(0, 400, 60), 'solid')], steptol=.02); print(n, '꽉 채움 g', round(m.volume()*1.24e-3, 1), flush=True)
