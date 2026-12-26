"""CAD 공용 치수표 만들기: layout.py / geom.py / pack.py 의 값 → cad/iface.json + cad/IFACE.md. python cad/make_iface.py
치수를 바꿀 때는 layout.py 나 geom.py 를 고치고 이것을 다시 돌린다. IFACE.md 와 iface.json 은 손으로 고치지 않는다."""
import sys, json, pathlib, datetime, numpy as np
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent))
import geom as G, layout as X, pack, hoop
p = json.loads(json.dumps(X.P)); L = json.load(open(HERE.parent/'layout.json', encoding='utf8')); A = json.load(open(HERE/'wingtail'/'params.json', encoding='utf8')) if (HERE/'wingtail'/'params.json').exists() else None
r1 = lambda v: [round(float(a), 1) for a in v]; m_ = lambda pat: round(sum(q['m'] for q in L['items'] if q['n'].startswith(pat)), 1); tb, pn, ou, H, S = p['tube'], p['pin'], p['outer'], p['hoop'], p['screw']; by, bz = p['boom_y'], p['boom_z']; ut = np.subtract((tb['x1'], 0, p['tail']['z']), (tb['x0'], 0, tb['z0']))
def pt(y, u): a, b = G.sec3(y); return r1([(np.interp(u, G.U, a[:,i])+np.interp(u, G.U, b[:,i]))/2 for i in range(3)])
tubes = []
def T(k, n, D, d, a, b, q=1, mirror=False, note=''): a, b = np.array(a, float), np.array(b, float); Lg = float(np.linalg.norm(b-a)); tubes.append(dict(k=k, name=n, OD=D, ID=d, length=round(Lg, 1), a=r1(a), b=r1(b), axis=[round(float(v), 4) for v in (b-a)/Lg], count=q, mirror=mirror, note=note))
sx, sz = p['spar']; T('SPAR', '안쪽 스파', 20, 18, (sx, -450, sz), (sx, 450, sz), note='끊지 않고 왼쪽에서 오른쪽까지 지나감. 어디에도 붙이지 않음: 날개를 뗄 때 빠짐 (구멍 한쪽 0.20)'); T('SPAR_IN', '안쪽 스파 속 보강관', 18, 12, (sx, -350, sz), (sx, 350, sz), note='겉을 17.7~17.8 로 갈아서 끼움'); T('SPAR_CORE', '안쪽 스파 속 심관', 12, 8, (sx, -160, sz), (sx, 160, sz))
T('OSPAR', '바깥 스파', ou['D'], ou['d'], ou['a'], ou['b'], 2, True, '받침 y 308 (C, 에폭시), y 391 허브 고리 (C, 에폭시), y 429 (A)'); T('PIN', '뿌리 뒤 핀', pn['D'], pn['d'], (pn['x'], pn['y0'], pn['z']), (pn['x'], pn['y1'], pn['z']), 2, True, '날개에 붙이고 몸통 쪽은 뺄 수 있게')
T('TAIL', '꼬리관', tb['D'], tb['d'], (tb['x0'], 0, tb['z0']), (tb['x1'], 0, p['tail']['z'])); f = lambda x: (x, 0, G.tube_z(x)); T('TAIL_IN', '꼬리관 뿌리 속관', 26, 24, f(230), f(460), note='겉을 25.7~25.8 로 갈아서 끼움')
T('BOOM', '붐', 25, 23, (p['xf']-30, by, bz), (p['xr']+30, by, bz), 2, True, f"접이 관절 가운데 x {p['joint'][0]:g}, {p['joint'][1]:g} 에서 끊김 (관절마다 45 뺌). 허브 속은 끊지 않음. 선 구멍은 안쪽 옆면 (z 48, 휨이 0 인 자리) 에 x 99~117, 296~314, 높이 9, 끝은 둥글게")
g = np.radians(p['tail']['G']); a_ = np.radians(p['tail']['inc'])
def vt(x, w): q = np.array([x, w*np.cos(g), p['tail']['z']+w*np.sin(g)])-G.TAIL_PV; return np.array([np.cos(a_)*q[0]+np.sin(a_)*q[2], q[1], -np.sin(a_)*q[0]+np.cos(a_)*q[2]])+G.TAIL_PV
rx = A['tail']['rod']['xR'] if A else 910.; w0, w1 = (A['tail']['rod']['w0'], A['tail']['rod']['w1']) if A else (6., 239.); T('VROD', 'V 판 봉', 10, 8, vt(rx, w0), vt(rx, w1), 2, True, '왼쪽 봉은 오른쪽 봉과 가운데에서 안 부딪히게 w 6 부터'); T('VROD_IN', 'V 판 봉 속관', 8, 6, vt(rx, w0), vt(rx, w0+120), 2, True, '새로 넣음 (V 판을 손으로 미는 힘 때문). 겉모양은 그대로')
for i, s in enumerate(('F', 'R')):
    B, F = np.array([H['bar_x'][i], H['bar_y'], H['bar_z'][i]]), np.array(H['foot'][i]); u = (F-B)/np.linalg.norm(F-B); Lg = hoop.leg_len(H, i); nm = '앞' if i == 0 else '뒤'
    T(f'HBAR_{s}', f'{nm} 가로관', H['bar'][0], H['bar'][1], B*[1, -1, 1]+[0, H['bend'], 0], B-[0, H['bend'], 0]); T(f'HLEG_{s}', f'{nm} 다리관', H['leg'][0], H['leg'][1], B+u*H['bend'], B+u*(Lg-H['rod_out']), 2, True); T(f'HROD_{s}', f'{nm} 미끄럼 봉', H['rod'][0], H['rod'][1], B+u*(Lg-8-110), B+u*(Lg-8), 2, True, '늘어난 자리. 눌리면 42 (토막까지 70) 올라감')
clear = [dict(k='관 ↔ 붙이는 구멍', per_side=.15, use='꼬리관 받침, 붐 허브 고리, 바깥 스파 고리, 꺾쇠 (Ø+0.3)', src='SPAN_2000_REPORT.md, tools/make_v3.py 의 0.15 (설계값)'), dict(k='관 ↔ 빼는 구멍', per_side=.20, use='뿌리 핀, 안쪽 스파 (부싱과 허브 고리), V 판 봉 (Ø+0.4)', src='V3_STL_REPORT.md: Ø22 에 Ø22.4 (설계값). A 는 0.4 로 씀'), dict(k='관 속 관', per_side=.12, use='속관은 갈아서 맞춤', src='SPAN_2000_REPORT.md 0.1~0.15 (설계값)'), dict(k='출력물 이음 혀', per_side=.15, use='에폭시 자리', src='design/cad 의 BOND_GAP 0.15 (설계값)'), dict(k='뚜껑, 블록 ↔ 껍질 속', per_side=.30, use='', src='tools/make_v3.py (설계값)'), dict(k='날개 뿌리 틈 y 110', per_side=.20, use='', src='V3_STL_REPORT.md (설계값)'), dict(k='M3 지나가는 구멍', dia=3.4, use='', src='옛 출력물 관례'), dict(k='M3×5.7 인서트 구멍', dia=4.0, use='기둥 Ø9 이상, 깊이 7', src='옛 출력물 관례'), dict(k='나일론 M4 지나가는 구멍', dia=4.5, use='너트 주머니 7.2, 깊이 4', src='규격 + 여유 (설계값)'), dict(k='자석 Ø6×3 구멍', dia=6.6, use='깊이 3.3', src='옛 출력물 관례'), dict(k='슬라이서 구멍 보정', dia=.1, use='"비행기 위아래2" 에 이미 들어 있음. CAD 에 또 넣지 않음', src='tools/make_3mf.py'), dict(k='측정한 끼움 값', dia=None, use='없음. 지금_출력해도됨 폴더에는 휨·재료·이음띠 시편만 있고 끼움 시편은 없음', src='C:/Users/a3162/Desktop/지금_출력해도됨_12-25/순서.txt')]
seg = lambda a, b: 2*X._raw(G.seg(a, b))/2*X.K_WING/2+G.seg(a, b)['wet']*(X.ROOT_W-.5)*X.RHO_PLA      # 한쪽
body = m_('출력 몸통 껍질')+m_('코 덮개')+m_('꼬리관 등줄기'); W0 = dict(walls='2줄 (1.0 mm)', infill='자이로이드 5 %')
parts = []
def P(mod, k, n, box, q, how, walls, infill, mass, join, note=''): bx = [round(b[1]-b[0]) for b in box]; parts.append(dict(module=mod, k=k, name=n, box=[r1(b) for b in box], size=bx, count=q, print=how, walls=walls, infill=infill, mass_g=round(float(mass)), join=join, note=note))
P('B', 'B0', '코 덮개 (빠짐)', ((-98, -38), (-49, 49), (42, 100)), 1, 'x -38 면을 바닥, 세워서', '3줄 (1.5)', '없음', 24, 'x -38 에서 혀 8 mm 로 B1 에 끼우고 옆에서 M3×8 4개', '모터를 뺄 때 이것만 뺌. 앞 구멍 Ø49 = 바람 들어가는 곳')
P('B', 'B1', '몸통 앞', ((-38, 150), (-110, 110), (41, 111)), 1, 'x -38 을 바닥, 세워서 (높이 188). B 가 정함', '2줄, 목 (x -38~0) 은 3줄', '자이로이드 5 %, 길이 방향 살 간격 35 이하', (body-24-29-90)*.45, 'x 150 에서 혀 10 mm 로 B2 에 에폭시. 혀는 옆판·블록이 지나는 자리를 비움', '위는 covers.front 로 열림, 배는 막힘 (바람 구멍 2개만)')
P('B', 'B2', '몸통 뒤', ((150, 388), (-110, 110), (49, 108)), 1, 'x 150 면을 바닥, 세워서 (높이 238)', '2줄', '자이로이드 5 %, 살 간격 35 이하', (body-24-29-90)*.55, 'x 150 에폭시. x 388 가운데 구멍으로 꼬리관이 나감', '스파 구멍 둘레에서는 이음 혀를 뺌')
P('B', 'B3', '등줄기 끝 (빠짐)', ((388, 512), (-31, 31), (50, 101)), 1, 'x 388 면을 바닥, 세워서', '3줄 (1.5)', '없음', 29, 'B2 에 혀 8 mm + M3×8 2개, 끝 고리 Ø32 는 관에 맞닿음', 'GPS 를 뒤로 빼는 문')
P('B', 'B4', '코 모터 받침', ((-51, -6), (-30.5, 30.5), (50, 86)), 1, 'x -51 면을 바닥 (층이 앞뒤로 쌓임. 볼트 자리 벽 4줄)', '4줄', '60 %', m_('코 모터 받침'), '옆판에 M3×12 8개 + 인서트', '모터 붙는 면 x -51, 판 두께 8, M3 4개가 지름 25 원 위 (제조사 도면). 선 지나는 창은 옆면')
P('B', 'B5', '배터리 받침', ((14, 114), (-30.5, 30.5), (48.5, 51)), 1, '눕혀서', '3줄', '100 %', 18, '옆면 날개 3.5 mm 가 z 59 까지 올라와 앞다리 블록의 M3×20 3개를 너트로 같이 씀 (x 34, 70, 106, z 54) + 에폭시. 따로 구멍 없음')
P('B', 'B6', '윗덮개 앞·뒤 + 빠른 뚜껑 (배터리, 전원 플러그)', ((-24, 325), (-98, 98), (75, 111)), 1, '앞은 x 150 면, 뒤도 x 150 면을 바닥, 세워서', '2줄', '15 %', 90, '덮개는 M3×8 과 인서트로 테두리에. 빠른 뚜껑은 앞 혀 + M3×8 1개', '네 조각. 자리는 covers, hatches 참고. 무게는 넷을 더한 것')
for i, s in enumerate(('F', 'R')): x = H['bar_x'][i]; z = H['bar_z'][i]; P('B', f'B7{s}', ('앞' if i == 0 else '뒤')+' 안장 (배 밑 덮개와 한 덩어리)', ((x-46, x+46), (-98, 98), (z-19, z+16)), 1, 'y -98 끝을 바닥, 세워서 (높이 196)', '2줄, 볼트 기둥 5줄', '8 %', 75, f"나일론 M4 4개 (x {x-S['pitch']/2:g}, {x+S['pitch']/2:g} / y ±41) 로 B8 에. 가로관은 에폭시", '모양 = f_center(hoop=P.hoop) 에서 f_center(hoop=None) 을 뺀 것. 배와 틈 0.2')
P('B', 'B8', '안장 블록 (앞 2, 뒤 2)', ((25, 115), (32.5, 49.5), (49, 61)), 4, '눕혀서', '4줄', '60 %', 7, '앞: M3×20 이 밖에서 블록 17 (머리 자리 5 파냄) → 옆판 2 → 배터리 받침 날개의 너트로 3개씩. 뒤: x 300, 320 은 머리 자리 8 파냄, 옆판 → C5 인서트 (C5 와 같은 나사). x 272 기둥은 M3×20, 머리 자리 5, 안쪽 너트 받침 (z 69). 모두 에폭시도', '뒤 x 344 나일론 볼트는 머리 자리를 8 파냄. 앞 기둥 (x 272) 은 z 60~74 로 높아짐')
P('B', 'B9', '꺾쇠', ((H['foot'][0][0]+30, 92), (80, 152), (-10, 54)), 4, '두 관 축이 바닥과 나란하게 눕혀서', '6줄', '100 %', m_('ㄷ자 꺾쇠')/4, '관 물림 가로 17~32, 다리 17~32. 에폭시', f"바깥 Ø{H['elbow']:g}, 구부러진 곳 반지름 {H['bend']:g}. 앞뒤가 각이 달라 2종")
P('B', 'B10', '다리 작은 것 (부싱, 토막, 스프링 자리)', ((0, 20), (0, 20), (0, 40)), 12, '세워서', '4줄', '100 %, 토막은 따로 시험', 3, '끼움')
for y0, y1, k, n, note in ((110, 155, 'C1', '날개 뿌리', '시위가 길어 x 240 에서 앞뒤 두 조각 (혀 8 mm 에폭시). 뿌리 리브 y 115, 플러그 자리'), (155, 355, 'C2', '안쪽 날개', '바깥 스파 앞 받침 y 308. 선 통로: 전원 Ø11, 신호 Ø6.6, 에일러론 Ø7, 피토 Ø7')):
    c = [G.at(y0)[0], G.at(y0)[0]+G.at(y0)[1]]; P('C', k, n, (c, (y0, y1), (50, 95)), 4 if k == 'C1' else 2, f'y {y0 if k == "C2" else y1} 면을 바닥, 세워서'+(' (대각선)' if k == 'C2' else ''), '2줄 (1.0)', '자이로이드 5 %, 받침 간격 35 이하', seg(y0, y1)/(2 if k == 'C1' else 1), f'y {y1} 에서 혀 8 mm + Ø4×24 핀 2개, 에폭시', note)
P('C', 'C3', '붐 허브 (날개 조각과 한 덩어리)', ((94, 357), (355, 411), (14, 90)), 2, 'y 391 에서 두 쪽 (355~391, 391~411) 으로 나눠 자른 면을 바닥, 대각선. C 제안', '4줄 (고리 둘레 6줄)', '15 %', seg(355, 411)+m_('출력 붐 허브')/2+m_('붐 허브 ESC')/2, 'y 355, y 411 에서 혀 8 mm + 핀. 붐과 바깥 스파 Ø16 은 에폭시, 안쪽 스파 Ø20 은 붙이지 않고 미끄럼 (구멍 Ø20.4)', '모양 = f_hub (안쪽 볼이 y 369 까지). ESC 는 x 164, 250, z 26.5. 두 ESC 사이 (x 198~216) 가 전원선 자리, 모터선은 바깥쪽 끝으로. 붐관은 끊지 않음. 앞뒤 바람 구멍')
P('C', 'C4', '꼬리관 앞 받침', ((222, 260), (-30.5, 30.5), (60, 92)), 1, 'x 면을 바닥', '4줄', '40 %', 30, '옆판에 M3×12 4개, 관은 에폭시', 'x 232.5 앞은 폭 ±28.3 (옆판 안쪽 덧판 2 mm 를 비킴)'); P('C', 'C5', '꼬리관 뒤 받침', ((284, 330), (-28.5, 28.5), (64.5, 91)), 1, 'x 면을 바닥', '4줄', '60 %', 36, '한쪽에 M3×20 2개 (x 300 z 73, x 320 z 71.6), B8 뒤 블록과 같은 나사. 안쪽에 옆판 덧판 2 mm (x 293~334)', '뒤집힌 U: 관의 옆과 위를 감쌈 (둘레의 73 %), 관 위 살 3 이상 (z 91), 아래만 열림 (배 껍질이 관 밑 1 mm). 뿌리 핀 구멍 Ø14.4 가 지나감')
P('C', 'C6', 'V 꼬리 가운데 블록', ((806, 1034), (-52, 52), (28, 92)), 1, 'x 806 끝을 바닥, 세워서 (높이 228)', '3줄 (1.5), 봉 소켓 6줄', '8 %', m_('출력 V 꼬리 가운데'), '꼬리관 물림 x 810~895 에폭시 + M3×20 1개. V 판은 w 48 에서 A 와 맞닿고, 판마다 M3×20 1개 (vtail.clamp) 로 붙잡음', '모양 = f_pod. 꼬리 서보 선 통로 Ø6 (wires 의 ts): 관 끝에서 V 봉 밑을 지나 판의 통로 (x 944) 로')
P('C', 'C7', '스파 부싱, 날개 클램프', ((190, 300), (92, 110), (58, 90)), 2, '눕혀서', '4줄', '40 %', (m_('출력 스파 부싱')+m_('출력 날개 클램프'))/2, '몸통 쪽 리브 y 105 에 에폭시. 클램프 M3×20 1개', '날개를 빼는 자리'); P('C', 'C8', '접이 관절·모터 클램프 맞춤 고리', ((0, 40), (0, 40), (0, 20)), 8, '세워서', '4줄', '100 %', 2, '산 부품을 잰 뒤에 만듦')
if A:
    for k, a, b, m in (('A1 (W1)', 411, 645, 127), ('A2 (W2)', 645, 820, 70), ('A3 (W3)', 820, 1000, 63)): P('A', k, '바깥 날개', ((G.at(a)[0], G.at(a)[0]+G.at(a)[1]), (a, b), (55, 90)), 2, '세워서', '1줄 0.5', '자이로이드 5 %', m, 'A 가 정함', '무게는 A 가 슬라이서로 잰 값')
    P('A', 'A4~', '에일러론, V 판, 러더베이터, 작은 것', ((850, 1020), (39, 291), (80, 264)), 1, 'A 가 정함', '1줄 0.5', 'A 가 정함', 321, 'A 가 정함', '무게는 A 가 슬라이서로 잰 값 (모두 더함)')
xs = np.linspace(196, 296, 11); rib = [r1((x, G.zlim(x, 105)[1]-2.2)) for x in xs]+[r1((x, G.zlim(x, 105)[0]+2.2)) for x in xs[::-1]]
wires = [dict(k=r['k'], frm=r['frm'], to=r['to'], awg=r['awg'], n=r['n'], P=[r1(q) for q in r['P']], channel_d=round(max(4., 2*r['r']+3), 1)) for r in L['packing_info']['routes']]; KP = L['packing_info']['keel']
def cross(r, y): q = np.array(r['P']); i = [j for j in range(len(q)-1) if (q[j][1]-y)*(q[j+1][1]-y) <= 0 and q[j][1] != q[j+1][1]]; return r1(q[i[0]]+(q[i[0]+1]-q[i[0]])*(y-q[i[0]][1])/(q[i[0]+1][1]-q[i[0]][1])) if i else None
face = {}
for y in (110, 155, 355, 411): le, c, _ = G.at(y); face[str(y)] = dict(le=round(float(le), 1), chord=round(float(c), 1), spar=[sx, y, sz], ospar=r1(np.array(ou['a'])+(np.array(ou['b'])-ou['a'])*(y-ou['a'][1])/(ou['b'][1]-ou['a'][1])) if y > 301 else None, pin=[pn['x'], y, pn['z']] if y < 228 else None, wires={r['k']: cross(r, y) for r in L['packing_info']['routes'] if r['k'] in ('wq1', 'es1', 'as1', 'tu') and cross(r, y)}, dowels=[pt(411, .6)] if y == 411 else [r1((x, y, sum(G.zlim(x, y))/2)) for x in {155: (118., 250.), 355: (160., 290.)}.get(y, ())])
UN = ['끼움 여유는 모두 설계값이다. 재 본 시편이 없다. 첫 조각을 뽑기 전에 Ø20·Ø28·Ø25·Ø14 구멍 고리 (0.10 / 0.15 / 0.20 / 0.25) 를 뽑아 맞춰 본다.', '착지 기준 3.6 km/h 는 제안이다. 사용자에게 알렸고 확인은 받지 않았다.', '나일론 M4 가 끊기는 힘 (510 N 가정), PLA 토막 (148 N ±20 %), 스프링 (2.0 N/mm) 은 재지 않았다.', '접이 관절과 리프트 모터 클램프는 산 부품이고 바깥 치수를 모른다. C8 은 잰 뒤에 만든다.', '뿌리 플러그 XT60H, 6핀, AS150U 의 크기와 선 휨 자리는 어림이다.', '에일러론 선이 x 207, y 165 에서 안쪽 스파 위로 넘어간다. 스파와 틈 0.4, 겉면까지 1.9 mm 라 납작하게 편다. 피토 튜브는 이제 스파 앞 (x 190) 으로 지나 뿌리 리브를 뚫지 않는다.', 'V 판을 붙잡는 M3×20 이 Ø10 관을 꿰뚫는다. 관 구멍 Ø3.1 은 조립할 때 블록을 틀 삼아 뚫는다. 실물로 확인하지 않았다.', 'V 꼬리 서보는 A 가 판 속 (w 104) 에 두었다. 배치도의 옛 자리 (y 22) 대신 그것을 쓴다.', f"무게 여유가 {p['wmax']-L['result']['mass']:.0f} g 뿐이다. 부품이 목표 무게를 넘으면 안 된다.", '안장 볼트가 끊긴 뒤 배와 프롭이 땅에 닿는 충격은 세지 않았다.', '몸통 뒤 덮개의 나사 자리와 뾰족한 뒤끝은 B 가 마지막으로 정한다.']
O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), script='concept_thin/cad/make_iface.py', units='mm, g, 도', axes='x 뒤쪽 +, y 오른쪽 +, z 위 +. 코 앞끝 x -98 (프롭 x -104)', source='concept_thin/layout.py, geom.py, pack.py', modules=dict(A=dict(folder='cad/wingtail', owns='바깥 날개 y 411~1000, 에일러론, V 판 w 48~360, 러더베이터'), B=dict(folder='cad/body', owns='몸통 |y| <= 110 (x -98~512), 뚜껑, 코 덮개와 모터 받침, 배터리 받침, 다리 전체'), C=dict(folder='cad/joints', owns='날개 110~411, 붐 허브, 뿌리 이음 (리브, 부싱, 클램프, 플러그 자리), 꼬리관 받침, V 꼬리 가운데 블록, 작은 받침')), rules=['남의 폴더와 공용 파일 (geom.py, layout.py, pack.py, 이 파일) 은 고치지 않는다. 바꿀 것이 있으면 배치 담당에게 말한다.', '겉모양은 geom.py 함수만 쓴다. 숫자를 따로 적지 않는다.', '출력물 하나는 240×240×240 안. 나사는 M3×8, 12, 20 과 인서트 M3×5.7. 예외: 안장 볼트 나일론 M4×30.'],
    outer=dict(wing='geom.sec3(y): 비틀림 포함 단면. twist(y) = 2 x (|y|-408.75)/591.25 도, 앞전이 내려감, 바깥 스파 가운데 선 둘레', center='geom.f_center(p, hoop=None, eps=0, lip=True) <= 0: 날개·몸통 + 코 + 등줄기. hoop=P.hoop 을 넣으면 안장까지', hub='geom.f_hub(p, 391) <= 0 (오른쪽)', pod='geom.f_pod(p, P.tail) <= 0', mesh='geom.mesh(f, 아래, 위, 칸): 닫힌 삼각형 그물', frozen='바깥 날개 y >= 411 과 V 판은 82beee1 에서 고정'),
    tubes=tubes, clearances=clear, keel=KP, root_rib=dict(t=2, y=[105, 115], count=4, outline=rib, holes=[dict(k='스파', x=sx, z=sz, d=20.4), dict(k='핀', x=pn['x'], z=pn['z'], d=14.4)], glue='위아래 껍질 턱 14 mm 폭, 길이 60 이상', note='y 105 는 몸통 (B 가 자리만, C 가 만듦), y 115 는 날개 (C)'), parts=parts, faces=face,
    hatches=[dict(k=k, x=a[:2], y=a[2:]) for k, a in (('배터리', [-8, 150, -29, 29]), ('전원 플러그', [150, 178, -89, -35]))], covers=dict(front=dict(opening=[[-24, 30], [34, 88], [150, 88]]), rear=dict(opening=[[150, 88], [245, 88], [325, 0]]), rim='구멍 밖으로 10 mm 턱, |y| 98 까지', screw='M3×8 + 인서트 깊이 7, 구멍 선에서 6 mm 밖, 겉면과 나란하게 머리를 묻음', zone='겉면 밑 Ø9×9', keep_out=['x 154~166, y -103~-93 (굵은 전원선)', 'x 184~192, |y| < 45 (옆판을 넘는 신호선, z 94~99)', 'x 155~165, y -40~-8 (배터리 선, z 94~99)'], hatch_lock='빠른 뚜껑마다 앞 혀 + M3×8 1개 (자석만 쓰지 않음). 배터리: x 145 y 0 이 뒤 덮개 앞 턱에. 전원 플러그: 앞 혀는 앞 덮개 밑, 나사는 x 182 y -62', text='앞: 폭 절반 x -24 에서 30, x 34~150 에서 88. 뒤: x 150~245 에서 88, 45도로 좁혀 x 325 에서 둥근 끝. 턱 10, M3×8. 빠른 뚜껑은 앞 혀 + M3×8 1개'), saddles=dict(bolt=S, x=[[x-S['pitch']/2, x+S['pitch']/2] for x in H['bar_x']], y=41, bar_z=H['bar_z'], note='나일론 M4×30 이 배 밑에서 올라와 안장 (B7), 배 껍질, 블록 (B8) 을 지나 스틸 너트로'), nose=dict(motor='AT3520 KV550, Ø43×43 (x -94~-51), M3 4개 지름 25 원 (0/90/180/270도), 프롭 어댑터 Ø22 x -100, 프롭 가운데 x -108', thrust_z=p['thrust_z'], inlet='Ø49 구멍과 스피너 Ø45 사이 고리 약 295 mm2 + 스피너 앞 구멍 (정해야 함)', outlet='배 쪽 구멍 2개 (x -30, y ±17, 34×16)', spinner='Ø45, 길이 46'),
    servos=[dict(k='에일러론', type='KST X08', **({'x': A['wing']['servo_x'], 'y': A['wing']['servo_y']} if A else {'x': 297, 'y': 620}), z=72, owner='A'), dict(k='V 꼬리', type='KST X08', **({'x': A['tail']['servo_x'], 'w': A['tail']['servo_w']} if A else {'x': 927, 'w': 104}), owner='A')], hinges=[dict(k='에일러론', y=p['ail'][:2], chord=p['ail'][2], a=pt(p['ail'][0], p['ail'][2]), b=pt(p['ail'][1], p['ail'][2])), dict(k='러더베이터', w=[48, 360], chord=.7)], wires=wires, plugs=[dict(k='XT60H 날개 전원', x=178, y=132, z=68, size=[17, 40, 10]), dict(k='6핀 날개 신호', x=150, y=132, z=68, size=[22, 34, 11]), dict(k='AS150U 전원 켬', x=158, y=-63, z=85.5, size=[24, 50, 14])], vtail=dict(p['tail'], pivot=G.TAIL_PV, order='14도가 아니라 G 36도로 벌린 뒤 y 축 둘레로 -1도 (앞이 내려감), 중심 x 890 z 52', joint_w=48, clamp=dict(screw='M3×20 + 인서트 M3×5.7, 판마다 1개', w=16, center=r1(vt(rx, 16)), axis='V 판 면에 수직', tube_hole=3.1, block_hole=3.4, each_side_min=5, head='머리 자리를 파서 M3×20 가운데가 관 가운데에 오게: 머리 바닥에서 관까지 5, 관 10, 반대쪽 인서트 5', pin=dict(D=4, x=880, w=[28, 66], block_depth=20, panel_depth=18, length=38, hole=4.3, note='A 의 판 구멍은 깊이 20 으로 다 만들어짐'), takes='빠짐 = 나사, 돌림 = Ø4 봉 + 나사. 계산은 layout.json loads.hand 의 V 판 붙잡기')), assembly=['옆판 2장에 코 받침, 배터리 받침, 꼬리관 받침, 안장 블록을 조여 뼈대를 만든다. 꼬리관을 받침에 붙인다.', '뼈대를 3.5 mm 들어 뒤 (x 150 구멍, y 31.5 에서 속 높이 53.7) 에서 B1 속으로 밀어 넣고 내려놓는다. 앞 덮개가 열려 있어 위에서 손으로 맞춘다.', 'B2 를 꼬리 쪽에서 끼워 B1 에 붙인다 (x 150). 부싱과 스파를 넣는다. 전장은 위 덮개 두 구멍으로 넣고 덮개를 조인다.', 'GPS 를 관에 달고 B3 를 끼운다. V 꼬리 가운데 블록을 붙인다.', 'ㄷ자 다리를 조립해 아래에서 나일론 볼트로 단다.', '날개 (C1, C2, C3, A) 를 이어 붙이고 뿌리에서 끼운다.'], mass=dict(total=L['result']['mass'], limit=p['wmax'], reserve=round(p['wmax']-L['result']['mass'])), uncertain=UN)
O['vtail']['order'] = 'G 36도로 벌린 뒤 y 축 둘레로 -1도 (앞이 내려감), 중심 x 890, z 52'
bad = [q['k'] for q in parts if q['module'] != 'A' and max(q['size']) > 240]; O['oversize_need_diagonal'] = bad
(HERE/'iface.json').write_text(json.dumps(O, ensure_ascii=False, indent=1, default=lambda v: v.item()), encoding='utf8')
t = lambda h, R: '| '+' | '.join(h)+' |\n|'+'---|'*len(h)+'\n'+''.join('| '+' | '.join(str(c) for c in r)+' |\n' for r in R); xyz = lambda a: '('+', '.join(f'{v:g}' for v in a)+')'
M = f'''# 출력용 CAD 공용 치수표

만든 때 {O['made']}. `python cad/make_iface.py` 가 만든다. 손으로 고치지 않는다. 기계가 읽는 같은 내용: `cad/iface.json`.
단위 mm. {O['axes']}. 판자리 w 는 V 판을 따라 가운데에서 잰 길이다.

## 누가 무엇을 만드나

'''+t(['모듈', '폴더 (이 폴더만 씀)', '맡은 것'], [[k, f"`{v['folder']}`", v['owns']] for k, v in O['modules'].items()])+'\n'+''.join(f'- {q}\n' for q in O['rules'])+'''
## 겉모양

'''+t(['무엇', '쓰는 함수'], [['날개', O['outer']['wing']], ['몸통, 코, 등줄기, 안장', O['outer']['center']], ['붐 허브', O['outer']['hub']], ['V 꼬리 가운데 블록', O['outer']['pod']], ['그물로', O['outer']['mesh']], ['고정', O['outer']['frozen']], ['V 판 자리', O['vtail']['order']]])+'''
몸통 뒷전은 |y| 110 까지 두께 1.2 mm 로 뭉툭하고 160 에서 0 이 된다. V 블록 뒷전은 w 37 까지 1.2, w 47 에서 A 의 판과 같은 1.0 이다.
세 함수는 모두 겉면까지 거리다 (밖이 +). 껍질 두께 t 는 `f <= 0` 에서 `f <= -t` 를 뺀다.

## 카본 관

'''+t(['이름', '바깥/안 지름', '길이', '한 끝', '다른 끝', '개수', '메모'], [[q['name'], f"{q['OD']:g} / {q['ID']:g}", q['length'], xyz(q['a']), xyz(q['b']), q['count'], q['note']+(' (좌우 거울)' if q['mirror'] else '')] for q in tubes])+f'''
## 옆판과 뿌리 리브

- 옆판: 카본 {KP['t']:g} mm 2장, 가운데 y ±{KP['y']:g}, x {p['plate']['x0']:g}~{p['plate']['x1']:g}. 바깥선 점 {len(KP['outline'])}개는 `iface.json` 의 `keel.outline`.
- 윗변 홈: x {pack.NOTCH[0]}~{pack.NOTCH[1]}, 깊이 5, 모서리 R5. 창: '''+', '.join(f"x {w['x'][0]}~{w['x'][1]} z {w['z'][0]}~{w['z'][1]}" for w in KP['windows'])+f''' (R5).
- 덧판 합쳐서 {KP['doubler_t']:g} mm ({KP['doubler_split']}): '''+', '.join(f"x {w['x'][0]}~{w['x'][1]} z {w['z'][0]}~{w['z'][1]}" for w in KP['doubler'])+f'''.
- 뒤 받침 자리 덧판: 안쪽 2 mm, x 293~334, z 66.6~76 (나사 구멍 둘레).
- 뿌리 리브: 카본 2 mm 4장, y ±105 (몸통 쪽), ±115 (날개 쪽), x 196~296.

'''+t(['옆판 구멍', '자리 (x, z)', '지름'], [[k, ', '.join(f"({h['x']:g}, {h['z']:g})" for h in KP['holes'] if h['k'] == k), next(h['d'] for h in KP['holes'] if h['k'] == k)] for k in dict.fromkeys(h['k'] for h in KP['holes'])])+'''
## 끼움 여유

재 본 값은 하나도 없다. 모두 설계값이다.

'''+t(['자리', '여유', '쓰는 곳', '출처'], [[q['k'], f"한쪽 {q['per_side']:.2f}" if 'per_side' in q else ('Ø'+format(q['dia'], 'g') if q['dia'] else '-'), q['use'], q['src']] for q in clear])+'''
## 조각 나누기와 출력

자르는 면: 몸통 x -38, 150, 388. 날개 y 110 (떼는 자리), 155, 355, 411. 바깥 날개는 A 가 정한다. '''+f"크기가 240 을 넘는 {', '.join(bad)} 는 바닥에서 대각선으로 놓는다.\n\n"+t(['조각', '이름', '차지하는 크기', '개수', '놓는 법', '벽', '속', '무게 (하나, g)', '잇는 법', '메모'], [[q['k'], q['name'], '×'.join(map(str, q['size'])), q['count'], q['print'], q['walls'], q['infill'], q['mass_g'], q['join'], q['note']] for q in parts])+f'''
이음 혀: 두께 1.2, 길이 8~10, 틈 0.15, 에폭시. 몸통 x 150 이음의 붙는 넓이는 약 5,000 mm2 이다. 전체 무게 {L['result']['mass']} g, 한계 {p['wmax']:g} g.

## 이음면마다 지나가는 것 (오른쪽)

'''+t(['면', '앞전 x / 시위', '안쪽 스파', '바깥 스파', '뒤 핀', '선', 'Ø4 맞춤 핀 (깊이 12)'], [[f'y {k}', f"{v['le']} / {v['chord']}", xyz(v['spar']), xyz(v['ospar']) if v['ospar'] else '-', xyz(v['pin']) if v['pin'] else '-', '; '.join({'wq1': 'ESC 전원', 'es1': 'ESC 신호', 'as1': '에일러론', 'tu': '피토'}[a]+' '+xyz(b) for a, b in v['wires'].items()), '; '.join(xyz(d) for d in v['dowels']) or '-'] for k, v in face.items()])+f'''
## 뚜껑, 안장, 코, 서보, 경첩

'''+t(['무엇', '치수'], [[h['k']+' 뚜껑', f"x {h['x'][0]}~{h['x'][1]}, y {h['y'][0]}~{h['y'][1]}"] for h in O['hatches']]+[['윗덮개', O['covers']['text']]]+[['앞 안장', f"가로관 x {H['bar_x'][0]:g} z {H['bar_z'][0]:g}. 볼트 x {O['saddles']['x'][0][0]:g}, {O['saddles']['x'][0][1]:g}, y ±41"], ['뒤 안장', f"가로관 x {H['bar_x'][1]:g} z {H['bar_z'][1]:g}. 볼트 x {O['saddles']['x'][1][0]:g}, {O['saddles']['x'][1][1]:g}, y ±41"], ['안장 볼트', O['saddles']['note']], ['발', f"앞 {xyz(H['foot'][0])}, 뒤 {xyz(H['foot'][1])}"], ['앞 모터', O['nose']['motor']+f", 축 z {p['thrust_z']:g}"], ['바람', O['nose']['inlet']+'. 나가는 곳: '+O['nose']['outlet']]]+[[s['k']+' 서보 (A)', ', '.join(f'{a} {b}' for a, b in s.items() if a in 'xywz')+', KST X08'] for s in O['servos']]+[['에일러론 경첩', f"{xyz(O['hinges'][0]['a'])} → {xyz(O['hinges'][0]['b'])}, 시위 75 %"], ['러더베이터 경첩', '시위 70 %, w 48~360'], ['V 판 붙잡기 (C6)', f"판마다 M3×20 1개가 w 16, {xyz(O['vtail']['clamp']['center'])} 에서 V 판 면에 수직으로 블록과 Ø10 관 (관 구멍 Ø3.1) 을 꿰뚫음. 반대쪽 인서트. 돌림은 x 880 의 Ø4 봉 (블록 속 20, 구멍 Ø4.3)"], ['플러그', '; '.join(f"{q['k']} {xyz((q['x'], q['y'], q['z']))} 크기 {'×'.join(map(str, q['size']))}" for q in O['plugs'])]])+'''
선이 지나는 점은 모두 `iface.json` 의 `wires` 에 있다 (`channel_d` = 통로 지름).

## 조립 차례

'''+''.join(f'{i+1}. {q}\n' for i, q in enumerate(O['assembly']))+'''
## 아직 확실하지 않은 것

'''+''.join(f'- {q}\n' for q in UN)
(HERE/'IFACE.md').write_text(M, encoding='utf8', newline='\n'); print(len(parts), 'parts', bad, {m: sum(q['mass_g']*q['count'] for q in parts if q['module'] == m) for m in 'ABC'})
