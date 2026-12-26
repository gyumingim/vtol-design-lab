"""12-26 PLA ↔ 카본관 (Ø25) 에폭시 접착 시편: 비틀어 끊기 3번. python tools/coupon_tube.py <폴더>  (make_v3 은 아직 안 부름)
찍을 것: A 받침 3개 + B 팔 1개, 카본관 토막 80 mm 1개. 벽 3줄 + 채움 15 %. 붙는 자리 둘레 5 mm 만 채움 100 % (허브 실물과 같음, 돌려주는 '채움' 도형 = 슬라이서 modifier).
허브와 같게 둔 것: 재료, 층 방향 (관이 누운 채 출력), 관 틈, 45도 지붕, 표면 처리 (PLA·관 #180 사포 → 알코올), 같은 에폭시, 24 시간.
A 는 띠 깊이 4 만 붙고 나머지는 느슨해서 관이 꺾이는 것만 막음. B 는 깊이 20 을 모두 붙임 (넓이 약 6배라 늘 A 가 먼저 떨어짐).
하는 법: A 를 탁자 끝에 양쪽 클램프, 팔 끝 구멍 (중심에서 200 mm) 을 팔과 직각으로 손저울로 당김. 끊어진 kg 와 떨어진 면 (PLA 쪽/관 쪽/PLA 가 뜯김) 을 적음.
다시 쓰기: 끊어지면 관의 쓴 끝 8 mm 를 잘라 새 면을 쓰고 새 A 만 붙임. B 와 관은 붙은 채 3번 다 씀 (자를 수 없으면 사포로 다시 갈되 그렇게 적음). 카본 자를 때 마스크·물.
읽는 법: 전단 MPa = 당긴 kg x 9.81 x 200 / (붙은 넓이 235 mm2 x 12.5). 5 MPa 가정이 맞으면 약 7.5 kg. 합격 = 3개 중 가장 낮은 값이 5.3 kg 이상 (3.5 MPa = 허브 거친 풀이의 접착 당김 1.75 x 2).
한계: 비틀기는 전단을 재는 시험임. 허브에서 가장 큰 것은 당김 (벗김) 이라, 벗김 세기는 간접으로만 앎. 3개는 흩어짐을 대강 보는 수. 모두 계산값.
둘째 시편 (PLA-PLA, 허브-날개 접착면): 네모 구멍 팔 B2 를 세워 뽑은 PLA 마개 C 의 네모 머리에 끼움. C 끝 고리면 (Ø25/Ø17) 을 받침 D 의 윗면에 붙여 비틂. C 는 판 바닥면, D 는 꽉 찬 윗면이고 둘 다 법선 = 층 방향 = 허브·날개 앞뒤 면과 같음. 틈 0.3 은 D 의 돌기 3개 (높이 0.3) 가 만듦. 가운데 심 (느슨) 은 꺾임만 막음.
C·D 는 한 번 쓰고 버림 (C 3개, D 3개, 팔 B2 는 끼우기만 해서 다시 씀). 전단 MPa = 당긴 kg x 9.81 x 200 / 2804 (= 2π/3 x (12.5³ - 8.5³)). 5 MPa 면 약 7.1 kg. 합격 기준은 접착 읽기 (반지름 1 mm 평균) 값이 정해진 뒤 적음."""
import sys, math, pathlib, numpy as np, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
D, FIT, LAND, ARM = 25.0, M.BOOM_FIT, 4.0, 200.0
def roofed(r, a, b): t = np.linspace(math.pi*.75, math.pi*2.25, 97); yc = 14.5*r/12.65; w = r*math.sqrt(2)-yc; return m3.Manifold.hull_points([(x, y, z) for y, z in [(r*math.cos(q), r*math.sin(q)) for q in t]+[(w, yc), (-w, yc)] for x in (a, b)])      # 축 x, 위가 45도 지붕: 허브 구멍과 같은 꼴
def octo(x0, x1, s=18., top=19., c=9.): return m3.Manifold.hull_points([(x, y, z) for x in (x0, x1) for y, z in ((-s, -s+c), (-s+c, -s), (s-c, -s), (s, -s+c), (s, top-c), (s-c, top), (-s+c, top), (-s, top-c))])
def parts():      # {이름: (몸, 채움 100 % 자리)}
    r = (D+FIT)/2; L = 28.; a = octo(0, L)+M.box(0, L, -45, 45, -18, -9)-roofed(r, -1, LAND+.1)-roofed(r+.25, LAND, L+1)-roofed(r+2, LAND, LAND+4)      # 띠 바로 뒤 홈 = 넘친 에폭시가 안 번지게
    arm = m3.Manifold.hull_points([(x, y, z) for x in (0., 10.) for y, z in ((0, -18), (ARM+8, -18), (ARM+8, -6), (14, 10), (0, 10))])
    b = octo(0, 20)+arm; hole = M.cyl((-1, ARM, -12), (11, ARM, -12), 3.25); sq = lambda e, h0, h1: M.box(-9-e, 9+e, -9-e, 9+e, h0, h1)
    c = M.cyl((0, 0, 0), (0, 0, 12), 25.)+m3.Manifold.hull_points([(12.4*math.cos(t), 12.4*math.sin(t), 7.) for t in np.linspace(0, 6.2, 60)]+[(u, v, 12.01) for u in (-11, 11) for v in (-11, 11)])+sq(2, 12, 33)-M.cyl((0, 0, -1), (0, 0, 10), 17.)      # C: 고리면이 판 바닥 (z 0), 위는 22 네모 머리 = 팔 B2 에 끼움 (층 사이 전단 6.3 MPa 라 접착보다 늦게 끊어짐; 18 이면 11.5 로 머리가 먼저 끊어짐)
    d = M.box(-45, 45, -17, 17, 0, 7)+M.cyl((0, 0, 6.9), (0, 0, 16), 16.4)      # D (찍는 자세는 뒤집지 않고 심이 위: 붙는 면은 꽉 찬 윗면)
    d = d+M.add(*[M.cyl((10.5*math.cos(q), 10.5*math.sin(q), 6.9), (10.5*math.cos(q), 10.5*math.sin(q), 7.3), 1.6) for q in (0, 2*math.pi/3, 4*math.pi/3)])
    b2 = b-hole-M.box(-1, 21, -11.15, 11.15, -11.15, 11.15); b = b-roofed(r, -1, 21)-hole
    return {'A받침_3개': (a, a^octo(-1, LAND+5)), 'B팔_1개': (b, b^octo(-1, 21)), 'PLA면_C마개_3개': (c, c), 'PLA면_D받침_3개': (d, d^M.cyl((0, 0, -1), (0, 0, 20), 36.)), 'PLA면_B2팔_1개': (b2, b2^octo(-1, 21))}
if __name__ == '__main__':
    dst = pathlib.Path(sys.argv[1]); dst.mkdir(parents=True, exist_ok=True)
    for n, (m, f) in parts().items():
        t = M.tm(m); M.save(m, dst/f'41_시편_관접착_{n}_PLA_벽3_채움15.stl', np.eye(3)); M.save(f, dst/f'41_시편_관접착_{n}_채움100자리(modifier).stl', np.eye(3)); s = m.volume(); core = max(s-t.area*1.3, 0)
        print(n, '닫힘', t.is_watertight, '덩이', len(m.decompose()), '꽉 찬 g', round(s*1.24e-3, 1), '벽 3+15 % 어림 g', round((s-.85*core*(1-f.volume()/s))*1.24e-3, 1), np.round(t.extents, 1))
