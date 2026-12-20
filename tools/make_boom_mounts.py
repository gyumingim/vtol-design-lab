"""12-19 (2) 허브 밑 ESC 자리 + 붐·꼬리 선 길 (보기·겹침 검사용, STL 은 안 만듦. 예전 ESC 받침 24·선 클립 25 는 허브가 대신함).
ESC = T-Motor Air 40A 55.6 x 25.2 x 11.3 (판매처 값. 다른 곳은 길이 68 -> 그 길이로도 검사). 선 굵기는 가정 (12 AWG 바깥 4.5, 모터선 3가닥 묶음 Ø9.7)."""
import sys, pathlib, numpy as np, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params
ESC, ESC_LONG, FOAM = (55.6, 25.2, 11.3), 68.0, 1.5      # 허브 턱과 ESC 사이 스펀지 테이프
ESC_X = M.HUB['esc']; FLOOR = -M.HUB['pad']-FOAM
ELEC = (106.0, 62.0)                                     # 전장 가운데 x, 밑 z (inside_v3 와 같음)
def bead(pts, d):
    s = [m3.Manifold.sphere(d/2, 24).translate([float(v) for v in q]) for q in pts]; return m3.Manifold.batch_boolean([m3.Manifold.batch_hull([a, b]) for a, b in zip(s, s[1:])], m3.OpType.Add)
def esc(p, k, L=ESC[0]): x = ESC_X[k]; y, z = p['boomY']+M.HUB['escY'], p['boomZ']+FLOOR; return M.box(x-L/2, x+L/2, y-ESC[1]/2, y+ESC[1]/2, z-ESC[2], z)
def motor_path(p, k):      # 모터 쪽 관 끝 -> 관 속 -> 선 방 -> 밑 (ESC 안쪽 끝 사이). 꺾이는 반지름 약 10
    Y, BZ = p['boomY'], p['boomZ']; xa, xb = M.hub_x()[:2]; s = 1 if k == 0 else -1; xe, end = (xa, p['boomX0']) if k == 0 else (xb, p['boomX1']); r = [(xe+s*9.5*np.sin(t), Y, BZ-9.5*(1-np.cos(t))) for t in np.linspace(0, np.pi/2, 7)]
    return [(end, Y, BZ)]+r+[(xe+s*9.5, Y, BZ-27)]
def power_path(p, k):      # 날개 전원 구멍 -> 허브 안쪽 옆 -> ESC 바깥 끝
    Y, BZ = p['boomY'], p['boomZ']; x, z, d = M.W_PWR; yo = Y-22.4; s = -1 if k == 0 else 1; xo = ESC_X[k]+s*(ESC[0]/2+7); zE = BZ+FLOOR-ESC[2]/2
    return [(x, 44, 48), (x, 44, z), (x, Y-32.5, z), (x, yo, 62), (x, yo, zE), (xo, yo, zE), (xo, Y+M.HUB['escY'], zE)]
def signal_path(p, k): Y, BZ = p['boomY'], p['boomZ']; x, z, d = M.W_SIG; s = -1 if k == 0 else 1; return [(x, 44, 48), (x, 44, z), (x, Y-31.5, z), (x, Y-21.5, 62), (x, Y-21.5, 30), (ESC_X[k]-s*(ESC[0]/2+2), Y-8, 24)]
TUBE_Z = 46.5
def tail_path(p, n):       # 전장 -> 몸통 오른쪽 벽 쪽 -> GPS 받침판 밑 -> 꼬리관 앞 끝 -> 관 속 -> 페어링 선 길 -> 서보 (E 엘리베이터, R 러더)
    T_ = M.tw(p['tail']); sx, sz = T_['b'][0]-870.8, T_['b'][1]-77.6; a, b = np.array(T_['a']), np.array(T_['b']); u = (b-a)/np.linalg.norm(b-a); q = lambda s, off=0: (a[0]+u[0]*s+u[1]*off, 0, a[1]+u[1]*s-u[0]*off)
    r = [(130, 30, 62), (145, 35, 52), (200, 36, 40), (240, 28.5, 33), (375, 24, 31), (430, 8, 30), (447, 2, 33), (452, 0, 42), (462, 0, TUBE_Z), (T_['x0']-14, 0, TUBE_Z), q(6, 2.5), q(np.linalg.norm(b-a)-7.31, 1.0)]      # 12-20: 끝점 = 길 끝 7.3 mm 앞 (예전 39 = 길이 46.31 - 7.31). 꼬리가 바뀌면 길 길이도 바뀜
    return r+([(866.2+sx, 0, 80+sz)] if n == 'E' else [(866.5+sx, 0, 80+sz), (869.5+sx, 0, 95+sz), (869.5+sx, 0, 107+sz)])
def placed(p):      # 비행기 자리: [(이름, 매니폴드, 종류)]
    out = []; D = M.design(p)
    for s in (1, -1):
        n = '오른쪽' if s > 0 else '왼쪽'; t = lambda m: m if s > 0 else M.mir(m)
        for k, q in enumerate(('앞', '뒤')):
            out += [(f'리프트 ESC {n} {q}', t(esc(p, k)), 'motor'), (f'모터선 3가닥 {n} {q} (붐 관 속)', t(bead(motor_path(p, k), 8)), 'wire'), (f'전원선 {n} {q} (12 AWG 2가닥)', t(bead(power_path(p, k), 6)), 'wirep'), (f'ESC 신호선 {n} {q}', t(bead(signal_path(p, k), 2.5)), 'wire')]
        out += [(f'붐 관 고리 {m_}', m, 'petg') for m_, m in D['collars' if s > 0 else 'collars_L'].items()]
    return out+[(f'꼬리 서보 선 {q} (꼬리관 속)', bead(tail_path(p, k), 3), 'wire') for k, q in (('E', '엘리베이터'), ('R', '러더'))]
