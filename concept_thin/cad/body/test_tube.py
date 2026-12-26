"""관 시험 판 -> test/시험3_관시험_마개.3mf + out/test.json 에 한 줄 더함 (시험1, 2 는 안 건드림).  python ../runjob.py 13 test_tube.py
시험 = ../../README.md '부러뜨리기 시험', '스파 시험', '뿌리 핀 시험'. 하중은 iface.json tube_tests"""
from test_parts import *; TT = IF['tube_tests']; BT = TT['break_test']; G_ = 9.81
def rod(d, L): return cyl((0, 0, 0), (0, 0, .6), d-1.2, d)+cyl((0, 0, .6), (0, 0, L-.6), d)+cyl((0, 0, L-.6), (0, 0, L), d, d-1.2)      # 양끝 모따기, 세워서 인쇄
def saddle(D, L, W, R, a=24.):
    """반원 받침: 관 축 = x, 홈 = 관 + 고무 1 mm. 등은 관 축을 가운데로 한 반지름 R 원호라, ±a 도 기울어도 닿는 곳이 관 바로 밑에 있음. 관 축을 세워서 인쇄"""
    t = np.radians(np.linspace(-a, a, 33)); arc = np.c_[R*np.sin(t), -R*np.cos(t)]; z = min(arc[-1, 1]+np.tan(np.radians(a))*(L/2-arc[-1, 0]), -D/2-3.5); p = np.vstack([[[-L/2, z]], arc, [[L/2, z], [L/2, 0], [-L/2, 0]]])
    m = Manifold.extrude(CrossSection([p]), W).transform(np.array([[1, 0, 0, 0], [0, 0, -1, W/2], [0, 1, 0, 0]], float)); return (m-cyl((-L, 0, 0), (L, 0, 0), D+2)).transform(SA.XU)
SP, PN = dict(D=20, W=32, R=26), dict(D=14, W=24, R=20)
if __name__ == '__main__':
    FU = dict(wall_loops='4', brim_width='3', **SA.SOL); P3 = []; add = lambda n, m, k: P3.extend(item(n if k == 1 else f'{n}_{i}', m, FU) for i in range(1, k+1))
    add('spar_plug_15.7x20', rod(15.7, 20), 2); add('test_plug_15.7x60', rod(15.7, 60), 4); add('test_plug_9.7x60', rod(9.7, 60), 2); add('test_plug_9.7x50', rod(9.7, 50), 2)      # 핀은 누름 자리가 ±25 라 가운데 둘은 50 (60 이면 서로 부딪힘)
    add('saddle_20x60', saddle(SP['D'], 60, SP['W'], SP['R']), 4); add('saddle_20x30', saddle(SP['D'], 30, SP['W'], SP['R']), 2); add('saddle_14x40', saddle(PN['D'], 40, PN['W'], PN['R']), 4); add('saddle_14x30', saddle(PN['D'], 30, PN['W'], PN['R']), 1)
    for n, V, T, *_ in P3: m = Manifold(Mesh(V.astype(np.float32), T.astype(np.uint32))); assert m.status() == m3.Error.NoError and len(m.decompose()) == 1, n; n[-2:] in ('_2', '_3', '_4') or trimesh.Trimesh(V, T, process=False).export(HERE/f'test/stl/{n}.stl')
    R_ = []
    def row(what, s, lim, need): R_.append(dict(what=what, MPa=round(s, 2), limit=lim, SF=round(lim/s, 1), need=need, ok=lim/s >= need)); print(R_[-1])
    for w, d, S, b, L in (('스파', 15.7, SP, BT['spar'], 60), ('핀', 9.7, PN, BT['pin'], 40)):
        F_ = b['total_N']/2; D, W, R = S['D'], S['W'], S['R']; h = R-D/2-1; H_ = F_/np.pi; arm = (D/2+1)/2+h/2; row(f'{w} 마개: 누름 {F_:.0f} N 을 마개 혼자 받음, 길이 {L}, 지름 눌림', F_/(d*L), 20., 1.8); row(f'{w} 마개: 쪼개지는 당김 2F/(pi d L)', 2*F_/(np.pi*d*L), 20., 1.8)
        row(f'{w} 받침: 홈 밑 {h:.0f} mm 가 벌어짐 (옆힘 F/pi, 길이 20 만 셈)', H_/(h*20)+H_*arm/(20*h*h/6), 20., 1.8); row(f'{w} 받침: 등이 강철판에 선으로 닿음 (Hertz, PLA E 2500)', float(np.sqrt(F_/W*2500/.87/(np.pi*R))), 40., 1.0)
        LL, a_ = b['span_mm']/1e3, b['span_mm']/2e3-b['pads_at_mm'][1]/1e3; k = b['deflection_mm']/1e3*24/(3*LL**2-4*a_**2); th = np.degrees(k*(LL/2-a_/2)); print(w, '받침에서 관 기울기', round(th, 1), '도 (받침은 24 도까지), 마개가 휨을 나눠 받는 몫 최대 %', round(100*2.5e9*np.pi/64*(d/1e3)**4/(b['M_Nm']/k), 1)); assert th < 22
    assert all(r['ok'] for r in R_); t = '시험3_관시험_마개'; f = OUT/'test.json'; J = json.load(open(f, encoding='utf8')); J[t] = slice_plate(t, P3, HERE/f'test/{t}.3mf'); assert J[t]['ok'], J[t]; J[t]['check'] = R_; print(J[t]); json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
