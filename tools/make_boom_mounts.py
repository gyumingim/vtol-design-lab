"""붐 배선 부품 (12-19): 24 ESC 받침 (4개), 25 선 클립 (14개). python tools/make_boom_mounts.py [출력 폴더]
단면 (y, z; 붐 중심 = 0) 을 붐 방향으로 늘인 모양 -> 세워서 뽑음 (서포트 없음). 붐 밑면에 붙고 카본은 안 뚫음.
ESC = T-Motor Air 40A 55.6 x 25.2 x 11.3 (판매처 값. 다른 곳은 길이 68 로 적음 -> 앞뒤를 터서 둘 다 들어감)."""
import sys, pathlib, math, numpy as np, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params
RB = 12.65                       # 붐 반지름 + 틈 0.15
TIE = (5.4, 2.0)                 # 케이블타이 (폭 4.8 까지) 길
FLOOR = -17.8                    # ESC·선이 닿는 면
ESC = (55.6, 25.2, 11.3)
ESC_X = (-125.0, 400.0)          # ESC 가운데 (페이지 x). 뒤는 날개 뒷전 (355) 뒤 = 타이가 붐을 감을 수 있는 자리
CLIP_X = (120.0, 40.0, -40.0, 290.0, 460.0, 530.0)      # 290 은 날개 밑이라 타이 대신 에폭시
def part(L, inner, lip, ties, notch):
    """L 길이, inner 안쪽 폭, lip 옆턱 높이, ties 받침을 붐에 묶는 길 (x), notch 전체를 감는 타이 홈 (x)"""
    hw = inner/2+1.6; B = M.box
    s = (B(-L/2, L/2, -hw, hw, FLOOR, -12.6)+B(-L/2, L/2, -min(hw, 10), min(hw, 10), -12.7, -9.0))-M.cyl((-L, 0, 0), (L, 0, 0), 2*RB)
    s += B(-L/2, L/2, -hw, -inner/2, FLOOR-lip, FLOOR)+B(-L/2, L/2, inner/2, hw, FLOOR-lip, FLOOR)
    for x in ties: s -= B(x-TIE[0]/2, x+TIE[0]/2, -50, 50, FLOOR+1.5, FLOOR+1.5+TIE[1])
    for x in notch:
        for k in (-1, 1): s -= B(x-TIE[0]/2, x+TIE[0]/2, min(k*(hw-.8), k*50), max(k*(hw-.8), k*50), -50, 0)
    return s
tray = lambda: part(70, 26.0, 6.0, (-24, 24), (0,))
clip = lambda: part(12, 14.0, 5.5, (0,), ())
def placed(p):      # 비행기 자리: [(이름, 매니폴드, 종류)]
    out = []
    for s in (1, -1):
        n = '오른쪽' if s > 0 else '왼쪽'; t = lambda m, x: m.translate([x, s*p['boomY'], p['boomZ']])
        for x, q in zip(ESC_X, ('앞', '뒤')): out += [(f'리프트 ESC 받침 {n} {q}', t(tray(), x), 'petg'), (f'리프트 ESC {n} {q}', t(M.box(-ESC[0]/2, ESC[0]/2, -ESC[1]/2, ESC[1]/2, FLOOR-ESC[2], FLOOR), x), 'motor')]
        out += [(f'붐 선 클립 {n} {i+1}', t(clip(), x), 'petg') for i, x in enumerate(CLIP_X)]
    return out
def main():
    dst = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else M.DESK/'출력_STL_075_v3'
    M.save(tray(), dst/'24_붐_ESC받침_PETG_같은것4개.stl', M.UP_X); M.save(clip(), dst/'25_붐_선클립_PETG_같은것14개.stl', M.UP_X)
    import trimesh
    p = v3_params.read(); one = lambda g: M.man(trimesh.load(next(dst.glob(g)))); blk = M.design(p)['block']
    hard = M.add(one('02_날개_오른쪽*'), one('02_날개_왼쪽*'), blk, M.mir(blk), *[M.cyl((p['boomX0'], s*p['boomY'], p['boomZ']), (p['boomX1'], s*p['boomY'], p['boomZ']), 25) for s in (1, -1)])
    P = placed(p); bad = [(n, round((m^hard).volume(), 3)) for n, m, _ in P if (m^hard).volume() > .01]
    bad += [(a[0], b[0]) for i, a in enumerate(P) for b in P[i+1:] if (a[1]^b[1]).volume() > .01]
    lift = p['liftX']; print('날개·블록·붐·서로 겹침:', bad or '없음', '/ 모터 가운데 ~ ESC 받침 끝', round(ESC_X[0]-35-lift[0], 1), round(lift[1]-ESC_X[1]-35, 1))
    if bad: raise SystemExit(1)
if __name__ == '__main__': main()
