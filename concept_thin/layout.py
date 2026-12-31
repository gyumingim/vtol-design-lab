"""얇은 몸통 배치·무게중심 계산 한 벌. python layout.py -> layout.json + layout_data.js (index.html 이 읽음)
좌표: 3D 보기 (x 뒤쪽 +, z 위 +, mm). 옛 표 x = 보기 x + 63.975 (리프트 모터 -131.025/663.975 ↔ -195/600, 날개 앞전 210.4 ↔ 146.4 로 두 번 확인)."""
import json, datetime, itertools, numpy as np, geom as G, aero, land, joints, perf, hoop, legs      # legs: 붐 허브 무게식만 씀
from pack import packing, plate_h, wire_mass
OFF = 63.975; RHO_PLA, RHO_C = 1.24e-3, 1.55e-3
P = dict(
    tail=dict(G=36., xr=850., cr=160., xt=900., ct=120., b=360., z=52., inc=-1.),     # 옛 V 판 = 42도, 140x340. 밑그림 = 46도, 297
    xf=-210., xr=625., boom_y=391., boom_z=48., joint=(-8., 440.), prop_r=228.6, prop_z=99.,
    nose=-72.5, nose_prop=-108., nose_r=165.1, thrust_z=69., motor_d=43., motor_l=43.,
    bat=(135., 52., 43.), bat_x=64., bat_z=74., bat_g=617., bat2=(136., 56., 45.), gps_x=370., esc_x=(-140., 555.), bat_cases=[('VEGA 617 g (판매처 값)', (135., 52., 43.), 617., 64.), ('VEGA 가 740 g 이면', (135., 52., 43.), 740., 64.), ('VEGA 740 g, 맨 뒤', (135., 52., 43.), 740., 79.), ('예비 EX-C40 711 g', (136., 56., 45.), 711., 79.), ('VEGA 617 g + 32 g GPS (Holybro M10)', (135., 52., 43.), 617., 64., 32.)], spar=(207., 73.5), split=110., ballast=6.0, ballast_x=-68.,
    outer=dict(D=16., d=14., a=(230., 301., 74.), b=(282., 904., 72.3)),      # 바깥 스파: 안쪽 스파 뒤에 나란히 겹쳐 y 301~451 을 두 받침 (y 308, 444) 으로 묶음. 4.8도 뒤로
    pin=dict(D=14., d=10., x=286., z=73., tail_hole=(14.8, 15.), y0=-135., y1=135., hold=(31.5, 115.), core=(10., [[-100., 0.], [0., 100.], [-123., -93.], [93., 123.]]), lock_y=129., ins=(246., 326.)),                    # 뿌리 뒤 핀
    rib=dict(doubler=dict(x=(262., 312.), t=2., y=(111.8, 113.8), inset=.3), top=dict(x=(272., 300.), up=.5), win_r=3., tube_hole=(189.2, 81.9, 9.), lock_ring=(5., 3.2)),      # 날개 리브 (y 115): 핀 둘레 카본 덧판, 윗변 올림, 네모 창 모서리 둥글림, 피토 튜브 구멍 (1.5 내림). 풀이 cad/rib_doubler.py. lock_ring = C1 잠금 나사 구멍의 알루미늄 고리
    tube=dict(D=28., d=26., x0=222., x1=895., z0=77.),                        # 꼬리관
    plate=dict(y=31.5, t=2., x0=-38., x1=334.),                               # 카본 옆판 2장 (배터리 양옆)
    keel=dict(t=2., dbl=4.5),      # 옆판 두께, 안쪽 덧판 두께
    foot=(55., 365.), foot_y=205., foot_z=-232., hub_x=(137., 307.), np_prop=-3.4, flex=6., screw=dict(pitch=72., toe=8., N=510., name='나일론 M4'), hoop=dict(bolts=dict(x=[[34., 106.], [246., 328.]], y=31.5, seat=[30.9, 34.3, 44.2, 48.7], belly_z=(46., 60.), k={'34': 1., '106': 1., '246': 1., '328': 1.72}, fe={'34': 145., '106': 155., '246': 190., '328': 212.}), bar_x=(70., 308.), bar_z=(34., 45.), bar_y=189., foot=[(55., 205., -232.), (365., 205., -232.)], bar=(20., 18.), bar_in=(17.7, 14., 0., 205.), bar_end=205., leg=(20., 18.), leg0=13., rod=(16., 14.), elbow=31., elbow_y0=136., elbow_g=45.9, grip=34., pre=18., k=1.2, stroke=63., fp=150., crush=12., ku=20., fric=5., ext=95., lap=[67., 67., 83.5, 83.5], tube_h=93.5, wire=1.6, spring_OD=17., spring_gap=2., foot_h=26.5, foot_g=30.), ail=(560., 960., .75), clmax=1.2, cruise=1.3, wmax=7280., skin=2., gap=3.)
ROOT_W, ROOT_W2 = 1.0, 1.0      # 날개 뿌리 (y 110~411) 껍질 두께 mm (두 줄)
SPT = dict(D=20., d=16., E=53.7e9, sig=400., src='Carbon Lab Japan 공개 참고값: 휨 세기 942 MPa, 휨 강성 53.7 GPa (https://cfrp-japan.com/pipe-size/). 허용 = 942/2 를 400 으로 자름. 완성 스파 시험이 조건')      # 안쪽 스파만 증거 값
E_C, SIG = 70e9, 200.      # 카본 (가정, 옛 해석과 같음)
tube = lambda D, d, L: np.pi/4*(D*D-d*d)*L*RHO_C
OLD = {q['n']: q for q in json.load(open(G.HERE/'old_items.json', encoding='utf8'))['items']}
def old(pat):
    r = [q for n, q in OLD.items() if n.startswith(pat)]; assert len(r) == 1, (pat, [q['n'] for q in r]); return r[0]
# ---- 옛 출력물로 맞춘 겉넓이 무게 식 ----
SO = G.ST.copy(); SO[:,1], SO[:,2], SO[:,3] = 146., 206., .14
_w = G.seg(52.5, 1000, ST=SO); _raw = lambda s: 2*(s['wet']*.5*RHO_PLA+s['vol']*.05*RHO_PLA)      # 벽 1줄 0.5 mm + 자이로이드 5 %
OLD_WING = sum(old(f'출력 날개 {i} ×2')['m'] for i in range(1, 6))+old('출력 에일러론')['m']; K_WING = OLD_WING/_raw(_w)
_R = np.array(json.load(open(G.ROOT/'results_2m/page_2m.json', encoding='utf8'))[0]['rings']); _wet = np.trapezoid(2*(2*_R[:,2]+_R[:,1]/(2*_R[:,2])), _R[:,0])
OLD_BODY = sum(old(n)['m'] for n in ('출력 몸통 1', '출력 몸통 2', '출력 몸통 3', '출력 몸통 4', '출력 뒤 뚜껑', '출력 배터리 윗뚜껑')); BODY_GSM = OLD_BODY/_wet      # g/mm2
REAL = dict(wing=606.4, vfix=163.7, rud=49.6, hatch_w=10.7, hatch_t=10.7, C1=182.7, C2=429.4, C3=275.5, C4=28.6, C5=24.4, C45=61.6, C6=55.5, C7=2.3, C8=6.1, B4=30.2, B0=20.2, B1=106.6, B2=123.9, B3=22.0, CF=44.6, CR=41.8, HB=18.4, HA=9.8, B5=16.1, E=22.8)      # 2026-12-30 밤, 지금 있는 3mf 의 슬라이서 순무게 (cad/body·joints·wingtail/out/slice.json). C3·C6 은 12-28 에 다시 만든 파일의 값 (out/slice_try.json: C3 74.5+63.8+74.1+63.3, C6 55.5. 3mf 도 그 파일). E 는 12-31 에 E1·E3 을 E8 (5.4)·E9 (2.7) 로 바꿈, 이 둘은 CAD 무게. C45 는 502f81b 로 굳힌 것. 12-31 낮: B2, B5 와 안장은 굳힌 다리 dee80f1. B1 모서리 채움 (53b4ef4) 과 CF·CR 의 두껍게 할 자리는 아직 안 들어감 (1~2 g 늘 수 있음)
FAIR = {'코': (48211, -21, 78, 36000), '등줄기': (37027, 371, 80, 21000), '안장': (58260, 194, 39, 22000), '허브': (25740, 236, 46, 0)}      # 매끈한 덮개 겉넓이 mm2, 가운데 x, z, 가려진 원래 겉넓이 (geom.f_center / f_hub 그물에서 잼, 가려진 몫은 나눈 어림)
# ---- 무게 표 ----
def items(p, pk):
    I = []; T = p['tail']; g = np.radians(T['G']); xf, xr, by, bz = p['xf'], p['xr'], p['boom_y'], p['boom_z']; sx, sz = p['spar']; tb, pn, ou = p['tube'], p['pin'], p['outer']
    def a(n, m, x, z, src, k='old', grp='기타'): I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp=grp))
    def o(pat, x, z, n=None, k=None, grp='기타', f=1.): q = old(pat); s = q['src']; a(n or q['n'], q['m']*f, x, z, '옛 표: '+s, k or ('slice' if '3mf' in s else 'spec' if ('제조사' in s or '판매' in s) else 'est' if '추정' in s else 'calc'), grp)
    B, W = G.seg(0, p['split']), G.seg(p['split'], 1000)
    PB = 'cad/body 슬라이서 (브림 뺌)'; bs = {'B0': -68, 'B1': 60, 'B2': 230, 'B3': 435, 'CF': 75, 'CR': 215, 'HB': 75, 'HA': 164}; ms = sum(REAL[k] for k in bs); a('출력 몸통 껍질 (B0~B3, 윗덮개 2, 빠른 뚜껑 2)', ms, sum(REAL[k]*v for k, v in bs.items())/ms, 76, PB+'. 어림은 553 이었음', 'slice', '껍질')
    Wi, Wo = G.seg(355, 411), G.seg(411, 1000); Wj = G.seg(p['split'], 355); xc_ = lambda q: (q['wet']*.5*q['xwet']+q['vol']*.05*q['xvol'])/(q['wet']*.5+q['vol']*.05); PW = 'cad/wingtail 슬라이서 (브림 뺌)'
    PJ_ = 'cad/joints 슬라이서 (브림 뺌)'; a('출력 날개 ×2 안쪽 (y 110~355, 조각 C1·C2)', REAL['C1']+REAL['C2'], xc_(Wj), G.ZW+4, PJ_+f". 어림은 {_raw(Wj)*K_WING+2*Wj['wet']*(ROOT_W-.5)*RHO_PLA:.0f} 이었음", 'slice', '껍질'); a('출력 붐 허브 조각 ×2 (C3, 날개 y 355~411)', REAL['C3'], 224, 60, PJ_, 'slice', '껍질'); a('붐 허브 조각 속 카본 부시 Ø18/16 × 51.5 ×2', 8.7, 237, 68, '계산 (cad/joints, 12-31)', 'calc'); a('붐 허브 조각 옆 가로 나사 (y 319) M3×25 스틸 ×2, 와셔', 3.1, 232, 68, '호칭 치수 추정 (cad/joints, 12-31)', 'est'); a('붐 허브 접착 가운데 부시 몫 (겉 1.0, 속 0.5)', 1.5, 237, 68, '추정: 겉 0.15 mm 층 (cad/joints), 속은 감사 지적', 'est'); a('붐 허브 접착', 10, 222, 60, '추정 (ESC 뚜껑이 없어져 나사·인서트 빠짐)', 'est'); a('뿌리 핀 심봉 Ø10 (100 ×1, 30 ×2)', 19.4, pn['x'], pn['z'], '계산 (모두 160 mm)', 'calc'); a('붐 끝 고리 ×2 (C8, 앞만. 뒤 끝은 테이프로 막음)', REAL['C8']/2, -235, bz, PJ_, 'slice'); a('출력 날개 ×2 바깥 (y 411~1000, 에일러론 포함)', REAL['wing'], xc_(Wo), G.ZW+4, PW+f'. 어림은 {_raw(Wo)*K_WING:.0f} 이었음', 'slice', '껍질'); a('에일러론 서보 뚜껑·혼 ×2', REAL['hatch_w'], 285, 68, PW, 'slice')
    xs = np.arange(p['plate']['x0'], p['plate']['x1']+1, 4.); hh = np.array([plate_h(x, p['plate']['y'])[1]-plate_h(x, p['plate']['y'])[0] for x in xs]); [a(n, m, x, z, '넓이 (cad/make_iface keel 그림, 창·구멍 뺌, 1.55 g/cm3, 갈기 전)', 'calc') for n, m, x, z in (('카본 옆판 2 mm ×2', 79.1, 115, 74), ('옆판 안쪽 덧판 2 mm ×2 (x 135~334 한 장)', 28.4, 220, 77), ('앞 바깥 덧판 2.5 mm ×2 (x 135~232)', 20.9, 184, 79), ('뒤 바깥 핀 덧판 2.5 mm ×2 (x 276~342)', 6.1, 306, 72))]
    a('윗덮개 M3×8·인서트 18벌', 24, 130, 98, '추정', 'est')
    a('배터리 받침 (B5)', REAL['B5'], pk['battery'][0], 50, PB, 'slice'); a('배터리 끈 다리·당김 끈', 10, pk['battery'][0], 55, '추정', 'est'); a('꼬리관 받침 블록 C45 (C4 와 C5 를 하나로)', REAL['C45'], 278, 77, PJ_, 'slice'); a('꼬리관 구멍 자리 속 덧관 (Ø26/24 토막을 길게 터서 넣음, 102 mm)', 10.4, 273, 75, '계산 + 접착', 'calc'); a('꼬리관 구멍 자리 겉 덧관 (Ø30/28 × 105 mm, x 230~335) + 접착', 18.3, 282.5, 74.8, '관 16 + 접착 2, 추정', 'est'); a('안장 볼트 알루미늄 L 발 ×8 (x 34, 106, 246, 328)', 29.2, 180.6, 57, 'cad/body CAD (12-31, dee80f1)', 'calc'); a('L 발 접착', 4, 181, 57, '추정', 'est'); a('꺾쇠 접착 ×4 (DP460)', 8.8, 189, 25, '계산 (cad/body)', 'calc'); a('전장 받침 7개 (E2, E4~E9)', REAL['E'], 150, 85, PB, 'slice')
    a('배터리 끈·폼·자석', 14.5, pk['battery'][0], 66, '옛 표: 추정', 'est')
    a('뿌리 핀 속 마개 ×2 (C7_plug)', REAL['C7'], pn['x'], pn['z'], PJ_, 'slice'); a('날개 리브 핀 둘레 덧판 2 mm ×2', 4.7, pn['x']+1, pn['z'], 'cad/rib_doubler.py 넓이', 'calc'); a('덧판 풀을 두껍게 (안쪽 0.30, 바깥 0.30)', 3.7, 240, 76, '넓이 x 두께: 안쪽 +1.9, 바깥 +1.4, 비스듬히 간 틈 메움 +0.4', 'est'); a('조종면 혼 나사 M2 × 8 ×4 (에일러론)', .8, 330, 70, '낱개 0.2 추정', 'est'); a('조종면 혼 나사 M2 × 8 ×4 (꼬리)', .8, 975, T['z']+55, '낱개 0.2 추정', 'est'); a('C45 라이너 Ø22/18', 10.2, 278, 75, 'joints 12-30', 'est'); a('C45 티타늄 가로 핀 Ø8 × 68.8 ×2, 멈춤 띠와 원판, 접착', 35.1, 273, 75, 'joints 12-30: 핀 30.6, 띠 1, 원판 0.5, 풀 3', 'est'); a('C45 나사 (M3×12 4, ×16 8)·8 mm 인서트 12', 18.1, 270, 74, '계산: 나사 11.6 (12-31, 짧아짐) + 인서트 6.5', 'calc'); a('꼬리관 속관을 x 222 까지 늘린 몫', 1, 226, 76.8, 'joints 12-30', 'calc'); a('뿌리 카본 리브 2 mm (몸통 ×2, 날개 ×2. 스파와 핀을 함께 묶음)', 2*6.4+2*10.7, 240, 72.5, 'cad/joints 넓이', 'calc')
    nx = p['nose']; o('앞 모터 AT3520', nx, p['thrust_z'], k='spec'); a('앞 프롭 APC 13×8E', 31, p['nose_prop'], p['thrust_z'], '추정 (13×6.5E 가 1.06 oz)', 'est'); o('스피너', p['nose_prop']-9, p['thrust_z'], n='스피너 Ø45 + 프롭 어댑터')
    a('코 모터 받침 (옆판 사이)', REAL['B4'], -22, p['thrust_z'], 'cad/body 슬라이서', 'slice'); a('코 받침 볼트 M3×12 ×8·인서트', 9, -22, p['thrust_z'], '세어 계산 (12-28)', 'calc'); a('앞 모터 나사 M3×12 ×4', 3, nx+28, p['thrust_z'], '세어 계산 (12-28)', 'calc')
    a('배터리 VEGA 6S 5200 (135×52×43)', p['bat_g'], *pk['battery'][::2], 'parts.json 판매처 값 (확인 필요, 740 g 도 따로 셈)', 'spec', '배터리')
    PJ = 'parts/parts.json'; a('비행 컨트롤러 Pixhawk 6C Mini A', 42.4, *pk['pixhawk'][::2], PJ, 'spec'); a('비행 컨트롤러 폼 테이프 네 모서리 (방진 받침 15 g 대신, 12-30)', 6, *pk['pixhawk'][::2], '추정. 진동 기록이 나쁘면 방진 받침으로 되돌림 (+9)', 'est'); a('나눔판 PDB-HEX', 12, *pk['pdb'][::2], PJ, 'spec'); a('콘덴서 390 µF 63 V', 10, *pk['cap'][::2], '추정', 'est'); a('서보 전원 BEC12S-PRO', 5, *pk['bec'][::2], PJ, 'spec'); a('예비 BEC12S-PRO', 5, *pk['bec2'][::2], PJ, 'spec'); a('BEC 합침 다이오드 (쇼트키 2개)·7.5 A 퓨즈', 6, *pk['diode'][::2], '추정', 'est'); a('수신기 RP3 V2 + 안테나', 4.6, *pk['receiver'][::2], PJ, 'spec'); a('GPS·나침반 GEP-M10-DQ (22×22×8.2)', p.get('gps_g', 8.), *pk['gps'][::2], PJ, 'spec'); a('부저', 3, *pk['buzzer'][::2], '추정', 'est'); a('앞 ESC Skywalker 60A V2', 68, *pk['esc'][::2], PJ, 'spec')
    for s, x in (('앞', xf), ('뒤', xr)):
        o(f'리프트 모터 MN501-S KV360 ×2 ({s}', x, 78, k='spec', grp='모터'); o(f'리프트 프롭 P18×6.1 ×2 ({s}', x, 102, k='est', grp='모터'); a(f'리프트 모터 받침 ×2 ({s}, RJX 클램프 2, 카본판 3 mm, 받침대, 나사)', 75.0, x, 52, 'cad/joints: 하나 37.5 g. 클램프는 CAD 로 볼트·너트까지 13.0 g (판매처 11.1 g 은 볼트가 든 값인지 안 적힘). 사면 볼트까지 하나 잰다', 'calc', '모터')
    [(o(f'리프트 ESC 6S 40 A ×2 ({h}', x, 48, n=f'리프트 ESC 6S 40 A ×2 ({h}, 붐 바깥 옆)'), a(f'리프트 ESC 콘덴서 1000 µF 35 V ×2 ({h})', 14, c, 48, '추정', 'est'), a(f'리프트 ESC 실리콘 받침·묶음끈 ×2 ({h})', 7, x, 48, '추정', 'est'), a(f'리프트 모터 총알 플러그·수축관 ×6 ({h})', 10, x+t, 48, '추정', 'est')) for h, x, c, t in (('앞', p['esc_x'][0], -118, -38), ('뒤', p['esc_x'][1], 533, 38))]; a('붐 흰 테이프 ×2 (밖에 나온 붐 한 바퀴 다)', 11.2, 195, 48, '추정: 넓이 640 cm2 × 175 g/m2 (받으면 잰다)', 'est'); a('붐 선 구멍 실리콘 4', 2.4, 207, 48, '추정', 'est')
    x0, x1 = xf-30, xr+30; a('붐 카본관 Ø25/23 ×2', 2*tube(25, 23, x1-x0-90), (x0+x1)/2, bz, '계산 (관절 자리 90 mm 뺌)', 'calc')
    a('붐 선 구멍 덧관 Ø28/26 × 84 mm ×2 (접착 넣음)', 25.0, 185, bz, '계산 22.0 + 접착 3 (cad/joints/boom_slot.py)', 'calc')
    o('접이 관절 ×2', p['joint'][0], bz, k='spec') if 0 else [a(f'접이 관절 ×2 ({s})', 164, x, bz, '옛 표: 판매 글 82 g', 'spec') for s, x in zip('앞뒤', p['joint'])]
    a('날개 안쪽 스파 Ø20/16 × 900 mm', tube(SPT['D'], SPT['d'], 900), sx, sz, '계산', 'calc'); a('날개 안쪽 스파 속 PLA 마개 Ø15.7 (20 ×2 옆판, 12 ×2 날개 리브 자리)', 13.7+1, sx, sz, 'cad/joints 슬라이서 13.7 + 접착 1', 'calc')
    Lo = np.hypot(ou['b'][0]-ou['a'][0], ou['b'][1]-ou['a'][1]); a(f"날개 바깥 스파 Ø{ou['D']:.0f}/{ou['d']:.0f} × {Lo:.0f} mm ×2", 2*tube(ou['D'], ou['d'], Lo), (ou['a'][0]+ou['b'][0])/2, 73, '계산', 'calc')
    a('뿌리 뒤 핀 Ø14/10 × 270 mm (한 토막, 몸통에 붙임)', tube(pn['D'], pn['d'], 270), pn['x'], pn['z'], '계산', 'calc'); a('뿌리 리브·핀 심봉 접착', 5, pn['x']-30, pn['z'], '추정 (턱과 먼 고리는 C1·C2 슬라이서 무게에 들어 있음)', 'est')
    xm = T['xr']+(T['xt']-T['xr'])*.45; fa = T['b']*(T['cr']+T['ct'])/2/(340*140); fb = T['b']/340; h = T['b']*np.sin(g)      # 판 무게 = 옛 판 x 넓이비, 봉 = 길이비
    a('출력 V 꼬리 가운데 블록 (C6)', REAL['C6'], 916.8, T['z']+6, PJ_, 'slice'); a('V 꼬리 블록 카본 판 1 mm ×2, 덧관 Ø12/10 × 42.8 ×2, 접착', 11, 910, T['z']+8, '계산 9.7 + 접착 1.3 (cad/joints)', 'calc'); a('꼬리 스키드 카본관 Ø10/8 × 69 + 고무 마개', 4, 971, 22, '계산 3 + 마개 1', 'calc'); a('출력 V 꼬리 고정판 ×2', REAL['vfix'], xm+53, T['z']+.45*h, PW, 'slice'); a('출력 러더베이터 ×2', REAL['rud'], xm+119, T['z']+.48*h, PW, 'slice'); a('꼬리 서보 뚜껑·혼 ×2', REAL['hatch_t'], 930, T['z']+55, PW, 'slice'); o('힌지 봉', xm+101, T['z']+.48*h, f=fb); o('꼬리 서보 KST', xm+77, T['z']+50); o('V 판 카본관', xm+56, T['z']+80, f=fb)
    a('V 판 작은 봉·나사·플러그', 7.2, T['xr']+40, T['z'], '옛 표', 'est'); L = tb['x1']-tb['x0']; a(f"꼬리관 Ø{tb['D']:.0f}/{tb['d']:.0f} × {L:.0f} mm", tube(tb['D'], tb['d'], L), tb['x0']+L/2, (tb['z0']+T['z'])/2, '계산', 'calc'); a('꼬리관 뿌리 속관 Ø26/24 × 230 mm (x 230~460)', tube(26, 24, 230), 345, 73, '계산', 'calc')
    o('에일러론 서보', 296, 72); o('피토', 170, 70)
    a('V 판 봉 속관 Ø8/6 × 120 mm ×2 (손으로 미는 힘 때문)', 2*tube(8, 6, 120), 910, T['z']+40, '계산', 'calc'); I += hoop.leg_items(p['hoop'])
    wm = wire_mass(p); V = '계산: 길이 x g/m (실리콘 전선 무게는 어림)'; a('몸통 속 전선', *wm['몸통'], 72, V, 'calc'); a('붐 속·날개 속 전원선 (ESC 신호선 포함)', *wm['붐'], bz, V, 'calc'); a('꼬리 서보 선', *wm['꼬리'], 63, V, 'calc')
    a('뿌리 플러그 XT60H ×2쌍', 15.4, 178, 68, PJ, 'spec'); a('뿌리 신호 플러그 6핀 ×2쌍', 12, 150, 68, '추정', 'est'); a('AS150U 한 쌍·납·수축관', 28, 158, 82, '추정: 한 쌍 17 g (한 판매처) + 납·수축관', 'est')
    a('나머지 나사·인서트·너트 29 (C45 것 뺌), 벨크로·묶음끈 20 (추정)', 49, 228, 60, 'parts/BUY_CARBON_HW.md 5번 (12-30) 의 수 × 낱개 무게. 윗덮개·코·모터 받침·안장처럼 줄이 따로 있는 것은 뺌', 'est'); a('접착제', 32, 290, 62, '옛 표: 추정', 'est')
    if p['ballast']: a('코 무게추 (코 덮개 옆벽 납 조각)', p['ballast'], p['ballast_x'], 69, '안정 여유 목표를 맞추려고 고른 값. 실물 무게중심을 재고 정함', 'calc')
    return I
def cg(I): M = sum(q['m'] for q in I); return M, sum(q['m']*q['x'] for q in I)/M, sum(q['m']*q['z'] for q in I)/M
def balance(p, pos): I = items(p, pos); return (I,)+cg(I)
def bat_cases(p):      # 배터리 종류·무게·자리마다 무게중심과 안정 여유
    S, mac, _ = G.ref(); R = []; T, tb = p['tail'], p['tube']; fl = 1/(1+.5*1.225*(100/3.6)**2*T['b']*(T['cr']+T['ct'])/1e6*4.4*np.cos(np.radians(T['G']))**2*.9*.62**2/(2*E_C*It(tb['D'], tb['d'])*1e-12))
    for n, d, g, bx, *gp in p['bat_cases']:
        q = dict(p, gps_g=gp[0] if gp else 8., bat=d, bat_g=g, bat_x=bx, bat_z=75. if d[2] > 44 else 74.); Q, i = packing(q); I, M, x, z = balance(q, {r['k']: r['c'] for r in Q if 'c' in r}); nt = aero.neutral(q, (x, z)); s = lambda e: round((float(aero.eta(nt, (x, z), e, mac))+q['np_prop']-x)/mac*100, 1)
        R.append(dict(name=n, dims=d, g=g, bat_x=bx, fits=not i['bad'] and not i['route_bad'] and all(r['ok'] for r in Q), mass=round(M), reserve=round(p['wmax']-M), cg=round(x, 1), sm08=s(.8), sm09=s(.9), sm08_flex100=s(.8*fl), hover_front_pct=round((p['xr']-x)/(p['xr']-p['xf'])*100, 1)))
    return R
def discs(p):
    r, by, pz = p['prop_r'], p['boom_y'], p['prop_z']; D = {}; pts = np.array([(G.at(y)[0]+u*G.at(y)[1], y) for y in np.arange(0, 1000.1, 4) for u in np.linspace(0, 1, 60)])
    for n, x in (('앞', p['xf']), ('뒤', p['xr'])): D[n+' 원판 ↔ 날개·몸통 (위에서 봄)'] = np.hypot(pts[:,0]-x, pts[:,1]-by).min()-r
    h = np.sqrt(p['nose_r']**2-(pz-p['thrust_z'])**2); D['앞 원판 ↔ 앞 프롭 (같은 높이)'] = np.hypot(p['nose_prop']-p['xf'], max(0, by-h))-r
    T = p['tail']; g = np.radians(T['G']); q = [(T['xr']+(T['xt']-T['xr'])*s+u*(T['cr']+(T['ct']-T['cr'])*s), s*T['b']*np.cos(g), T['z']+s*T['b']*np.sin(g)) for s in np.linspace(0, 1, 40) for u in (0, .5, 1)]
    D['앞 원판 ↔ 앞 프롭 (붐 휨·관절 유격 뺌)'] = D['앞 원판 ↔ 앞 프롭 (같은 높이)']-p['flex']; D['뒤 원판 ↔ V 꼬리'] = min(np.hypot(max(0, np.hypot(x-p['xr'], y-by)-r), z-pz) for x, y, z in q); D['원판 ↔ 꼬리관'] = by-r-p['tube']['D']/2
    q = p['hoop']; D['앞다리 ↔ 앞 프롭 (앞뒤)'] = q['foot'][0][0]-12-p['nose_prop']; D['접은 붐·모터 ↔ 다리 (앞뒤로, 앞뒤 가운데 작은 쪽)'] = min(q['bar_x'][0]-q['elbow']/2-(p['joint'][0]+30), p['joint'][1]-30-q['bar_x'][1]-q['elbow']/2); D['뒷다리 ↔ 뒤 리프트 원판 (위아래)'] = pz-15-q['bar_z'][1]-q['elbow']/2
    D['앞뒤 원판 사이'] = p['xr']-p['xf']-2*r; D['좌우 원판 사이'] = 2*(by-r); return {k: round(float(v), 1) for k, v in D.items()}
# ---- 하중 ----
Zt = lambda D, d=0: np.pi/32*(D**4-d**4)/D; It = lambda D, d=0: np.pi/64*(D**4-d**4)
def points(p, I):      # 무게점 [kg, x, y, z (m)] 과 묶음 이름
    pt, tg = [], []; add = lambda m, x, y, z, t: (pt.append([m/1e3, x/1e3, y/1e3, z/1e3]), tg.append(t)); by = p['boom_y']; ys = np.arange(120, 1000, 20.); cw = np.array([G.at(y)[1] for y in ys]); cw = cw/cw.sum(); xw = np.array([G.at(y)[0]+.42*G.at(y)[1] for y in ys]); g = np.radians(p['tail']['G']); T = p['tail']
    for q in I:
        n, m, x, z = q['n'], q['m'], q['x'], q['z']
        if n.startswith('출력 날개 ×2'): sl = ys > 411 if '바깥' in n else ys < 355; c_ = cw[sl]/cw[sl].sum(); dx = x-(c_*xw[sl]).sum(); [add(m/2*c, a+dx, s*y, z, 'wing') for y, c, a in zip(ys[sl], c_, xw[sl]) for s in (1, -1)]
        elif '붐 허브 조각' in n or '붐 허브 접착' in n: [add(m/2, x, s*383, z, 'wing') for s in (1, -1)]
        elif n.startswith('ㄷ자'):      # 아래쪽 발 질량은 따로 풂
            if not any(k in n for k in ('미끄럼 봉', '고무 발')): i = 0 if '(앞)' in n else 1; yy = 45 if '가로관' in n or '안장' in n else 108 if '꺾쇠' in n else 150; [add(m/2, x, s*yy, z, 'leg') for s in (1, -1)]
        elif '바깥 스파' in n: a, b = p['outer']['a'], p['outer']['b']; [add(m/20, a[0]+(b[0]-a[0])*u, s*(a[1]+(b[1]-a[1])*u), z, 'wing') for u in np.linspace(.05, .95, 10) for s in (1, -1)]
        elif n.startswith('에일러론 서보'): [add(m/2, x, s*(620 if '선' not in n[8:] else 360), z, 'wing') for s in (1, -1)]
        elif '겹침 받침' in n: [add(m/2, x, s*308, z, 'wing') for s in (1, -1)]
        elif '피토' in n: add(m, x, 660, z, 'wing')
        elif any(k in n for k in ('리프트', '붐', '접이 관절')):      # 붐관·선은 길이로 나눔
            if '붐 카본관' in n or '붐 속' in n: [add(m/20, xx, s*by, z, 'boom') for xx in np.linspace(p['xf'], p['xr'], 10) for s in (1, -1)]
            else: [add(m/2, x, s*by, z, 'boom') for s in (1, -1)]
        elif any(k in n for k in ('V 꼬리 고정판', '러더베이터', '힌지 봉', 'V 판 카본관')): [add(m/2, x, s*.45*T['b']*np.cos(g), T['z']+.45*T['b']*np.sin(g), 'tail') for s in (1, -1)]
        elif '꼬리 서보 선' in n or '꼬리관 Ø' in n: L0, L1 = p['tube']['x0'], p['tube']['x1']; [add(m/20, xx, 0, z, 'tail' if xx > 316 else 'core') for xx in np.linspace(L0, L1, 20)]
        elif x > 650: add(m, x, 0, z, 'tail')
        elif '안쪽 스파' in n or n == '스파 겹관 접착': [add(m/8, x, y, z, 'core' if abs(y) < 110 else 'wing') for y in np.linspace(-300, 300, 8)]
        else: add(m, x, 0, z, 'core')
    return np.array(pt), np.array(tg)
def cutset(p, pt, tg, side=1):      # side = 1 오른쪽, -1 왼쪽 날개
    x, y, z = pt[:,1], side*pt[:,2], pt[:,3]; F = np.array([(a/1e3, s*p['foot_y']/1e3, p['foot_z']/1e3) for a in p['foot'] for s in (side, -side)]); zb, zs, by = p['boom_z']/1e3, p['spar'][1]/1e3, p['boom_y']/1e3; sx = p['spar'][0]/1e3; tb = p['tube']; T = p['tail']; g = np.radians(T['G'])
    fq = lambda I, L, m: float(np.sqrt(3*E_C*I*1e-12/L**3/m)/2/np.pi); tl = tg == 'tail'; mt = pt[tl,0].sum(); Lt = (pt[tl,0]*x[tl]).sum()/mt-.316; Ib = It(25, 23); core = (tg == 'core') | tl | (tg == 'leg'); mc = pt[core,0].sum(); mo = pt[~core,0].sum(); ks = 48*SPT['E']*It(SPT['D'], SPT['d'])*1e-12/(2*by)**3; fs = float(np.sqrt(ks*(mc+mo)/(mc*mo))/2/np.pi); ft = 19.      # 날개 뿌리 비틀림 떨림: 붐·날개 관성 0.108 kg m2 + 껍질·핀 강성이면 11~16 Hz, 몸통도 함께 돌면 15~21 Hz (추정). 그 안에서 하중이 가장 커지는 19 로 셈 (27 Hz 로 세던 옛 값은 28 N m, 지금 33)
    b = (tg == 'boom') & (y > 0); w = (tg == 'wing') & (y > 0); no = np.zeros(4, bool); ff = (F[:,1] > 0) & (F[:,0] < .2); fr = (F[:,1] > 0) & (F[:,0] > .2); fa = F[:,1] > 0; hx = (.137, .307); j = [q/1e3 for q in p['joint']]
    C = {'꼬리관 뿌리': dict(sel=tl, foot=no, at=np.array([.323, 0, .073]), fr=fq(It(tb['D'], tb['d']), Lt, mt)), '꼬리관 x 460 (속관 끝)': dict(sel=tl & (x > .46), foot=no, at=np.array([.46, 0, .067]), fr=fq(It(tb['D'], tb['d']), Lt, mt)), '붐 앞 허브 끝': dict(sel=b & (x < hx[0]), foot=ff, at=np.array([hx[0], by, zb]), fr=fq(Ib, hx[0]-p['xf']/1e3, .25)), '붐 뒤 허브 끝': dict(sel=b & (x > hx[1]), foot=fr, at=np.array([hx[1], by, zb]), fr=fq(Ib, p['xr']/1e3-hx[1], .25)),
        '접이 관절 앞': dict(sel=b & (x < j[0]-.001), foot=no, at=np.array([j[0], by, zb]), fr=fq(Ib, hx[0]-p['xf']/1e3, .25)), '접이 관절 뒤': dict(sel=b & (x > j[1]+.001), foot=no, at=np.array([j[1], by, zb]), fr=fq(Ib, p['xr']/1e3-hx[1], .25)),
        '앞 스파 y 300 (속 보강관 끝)': dict(sel=(b | w) & (y > .30), foot=fa, at=np.array([sx, .30, zs]), fr=fs), '날개 뿌리 y 110': dict(sel=(b | w) & (y > .11), foot=fa, at=np.array([sx, .11, zs]), fr=ft), '앞 스파 y 25': dict(sel=(b | w) & (y > .11), foot=fa, at=np.array([sx, .0245, zs]), fr=fs), '앞 스파 y 160 (심관 끝)': dict(sel=(b | w) & (y > .16), foot=fa, at=np.array([sx, .16, zs]), fr=fs), '앞 스파 y 371': dict(sel=(b | w) & (y > .371), foot=fa, at=np.array([sx, .371, zs]), fr=fs),
        '바깥 스파 y 571': dict(sel=w & (y > .571), foot=no, at=np.array([.255, .571, zs]), fr=fq(It(p['outer']['D'], p['outer']['d']), .25, max(.05, pt[w & (y > .451),0].sum()))),
        '바깥 스파 y 451': dict(sel=w & (y > .451), foot=no, at=np.array([.239, .451, zs]), fr=fq(It(p['outer']['D'], p['outer']['d']), .25, max(.05, pt[w & (y > .451),0].sum()))), '옆판 (앞쪽 짐)': dict(sel=(tg == 'core') & (x < sx-.001), foot=no, at=np.array([sx, 0, zs]), fr=fs),
        'V 판 뿌리': dict(sel=tl & (y > .05), foot=no, at=np.array([.93, .017, .065]), fr=fq(It(10, 8), .13, .16))}
    F[:,1] *= side      # y 를 뒤집어 고른 것을 되돌림
    for c in C.values(): c['at'] = c['at']*[1, side, 1]
    return F, C
def flight(pt, F, Fo):      # 힘을 받은 단단한 몸이 받는 가속도로 바로 셈
    M, c, r, I = land.body(pt); f = F-c; al = np.linalg.solve(I, np.cross(f, Fo).sum(0)); a = Fo.sum(0)/M; z = np.zeros(3); g = np.array([0, 0, -land.g0]); return dict(H=[(0., a+g, al, z, Fo, np.zeros(4), g)], M=M, c=c)
def parts_load(M, p, thr=None, side=1):
    """자리별 모멘트 -> 카본 응력 (MPa)·안전율"""
    h = lambda n, ax: float(np.sqrt((M[n][:,ax]**2).sum(1)).max()); T = float(np.abs(M['날개 뿌리 y 110'][:,1]).max()); tb, ou, pn = p['tube'], p['outer'], p['pin']; arm = (pn['x']-p['spar'][0])/1e3; Fp = T/arm; R = {}
    def add(n, Nm, Z, sig=SIG): s = Nm*1e3/Z; R[n] = dict(Nm=round(Nm, 1), MPa=round(s), sf=round(sig/max(s, 1e-6), 2))
    ZS, SS = Zt(SPT['D'], SPT['d']), SPT['sig']      # 핀도 같은 곳의 관
    # 뿌리 핀은 관 하나가 옆판 (y ±31.5) 에 붙고 날개 리브 (y ±115) 가 거기 끼워짐. 비틀림을 핀이 다 나르고 스파는 (전체 휨 - 핀 몫) 을 받음. 핀 몫은 옆판 사이에서 가장 크고 y 115 에서 0. 부호와 때를 맞춰 더함
    a0, a1 = pn['hold']; Mp = lambda y: side*(-1)*M['날개 뿌리 y 110'][:,1]/arm*(a1-np.clip(y, a0, a1))/1e3; sp = lambda k, y: float(np.hypot(M[k][:,0]-Mp(y), M[k][:,2]).max())
    add('꼬리관 뿌리 (속관 있음)', h('꼬리관 뿌리', [1, 2]), Zt(tb['D'], tb['d']-2)); add('꼬리관 x 460 (속관 끝)', h('꼬리관 x 460 (속관 끝)', [1, 2]), Zt(tb['D'], tb['d'])); add('붐 앞 허브 끝', h('붐 앞 허브 끝', [1, 2]), Zt(25, 23)); add('붐 뒤 허브 끝', h('붐 뒤 허브 끝', [1, 2]), Zt(25, 23)); add('앞 스파 가운데 (옆판 사이)', sp('앞 스파 y 25', a0), ZS, SS)
    add('앞 스파 y 115', sp('날개 뿌리 y 110', a1), ZS, SS); add('앞 스파 y 371 (바깥 스파 몫 뺌)', float(np.hypot(*(M['앞 스파 y 371']-M['바깥 스파 y 451']*(63/136))[:,[0, 2]].T).max()), ZS, SS); add('바깥 스파 y 451', h('바깥 스파 y 451', [0, 2]), Zt(ou['D'], ou['d']))
    Mc = float(np.hypot(M['날개 뿌리 y 110'][:,1]/arm*(a1-a0)/1e3, .3*M['앞 스파 y 25'][:,2]).max()); add('뿌리 뒤 핀 옆판 사이 (관만 셈)', Mc, Zt(pn['D'], pn['d']), SS); add('V 판 뿌리 관 Ø10/8', h('V 판 뿌리', [0, 2]), Zt(10, 8)); hp = plate_h(207, p['plate']['y'])[1]-plate_h(207, p['plate']['y'])[0]; None
    le, c, tc = G.at(200); a, b = G.foil(200, tc); Am = np.trapezoid(a-b, G.U)*c*c*.92; J = max(h('접이 관절 앞', [1, 2]), h('접이 관절 뒤', [1, 2]))
    R['뿌리 비틀림'] = dict(Nm=round(T, 1), 핀_짝힘_N=round(Fp), 날개껍질_MPa=round(T*1e3/(2*Am*ROOT_W), 1)); R['접이 관절'] = dict(Nm=round(J, 1), sf_시험하중_27Nm=round(27/max(J, 1e-6), 1)); return R
def ail_lift(ys, p, deg=25., eff=.6, V=100/3.6):      # 에일러론을 끝까지 쳤을 때 띠마다 늘어나는 양력 N (한쪽, 양력선 식). eff = 25도에서 실제 효과 60 %
    N = 60; th = np.arange(1, N+1)*np.pi/(N+1); n = np.arange(1, N+1); Y = np.cos(th); c = np.array([G.at(abs(a)*1e3)[1] for a in Y])/1e3; A = np.array([[np.sin(k*t)*(8/(5.9*q)+k/np.sin(t)) for k in n] for t, q in zip(th, c)]); a, b, h = p['ail']; tf = np.arccos(2*(1-h)-1); tau = 1-(tf-np.sin(tf))/np.pi
    al = np.radians(deg)*tau*eff*np.sign(Y)*((abs(Y) > a/1e3) & (abs(Y) < b/1e3)); K = np.linalg.solve(A, al); return np.array([(K*np.sin(n*np.arccos(y/1e3))).sum() for y in ys])*8*.5*1.225*V*V*(ys[1]-ys[0])/1e3
def loads(p, I):
    pt, tg = points(p, I); C = cutset(p, pt, tg, 1)[1]; HR = hoop.run(p, pt, tg); O = {'착지 3.6 km/h, 3도까지': HR['cases'][0]['frame'], '착지 7.2 km/h, 3도까지 (다리 토막 희생)': HR['cases'][1]['frame']}
    # 비행
    n = 3.8; ys = np.arange(5, 1000, 10.); cc = np.array([G.at(y)[1] for y in ys]); el = np.sqrt(1-(ys/1000)**2); d = cc/cc.sum()+el/el.sum(); d /= d.sum(); W = pt[:,0].sum()*land.g0; q4 = np.array([G.at(y)[0]+.25*G.at(y)[1] for y in ys]); xc = (pt[:,0]*pt[:,1]).sum()/pt[:,0].sum()*1e3; xl = (d*q4).sum(); xt = 930.; Lt = n*W*(xc-xl)/(xt-xl); Lw = n*W-Lt
    P3 = np.array([(a, s*y, 70) for y, a in zip(ys, q4) for s in (1, -1)]+[(xt, s*150, 160) for s in (1, -1)])/1e3; Fz = np.array([Lw*k/2 for k in d for s in (1, -1)]+[Lt/2]*2); f3 = np.c_[0*Fz, 0*Fz, Fz]
    def fl(nm, Pp, Ff):
        o = flight(pt, Pp, Ff); D = {}
        for k, c in C.items(): c = dict(c); a = c['at']; y = Pp[:,1]; x = Pp[:,0]; c['foot'] = {'꼬': x > .6 if '당김' in nm else np.zeros(len(y), bool), 'V': (x > .6) & (y > 0) if '당김' in nm else np.zeros(len(y), bool)}.get(k[0], (y > a[1]) & (x < .7) if ('스파' in k or '뿌리 y' in k) else (y > .3) & (np.abs(Pp[:,2]-.09) < .005) & ((x < a[0]) if '앞' in k else (x > a[0])) if ('붐' in k or '관절' in k) else np.zeros(len(y), bool)); c['fr'] = None; D[k] = c
        O[nm] = parts_load({k: v['Md'] for k, v in land.cuts(o, pt, Pp, D).items()}, p)
        c = dict(sel=((tg == 'core') | (tg == 'leg')) & (pt[:,1] < .172), foot=np.zeros(len(Pp), bool), at=np.array([.172, 0, .0735]), fr=None); m = float(np.abs(land.cuts(o, pt, Pp, dict(a=c))['a']['M'][:,1]).max()); s_ = 1.8*m*1e3/(2*(p['keel']['t']+p['keel']['dbl'])*26**2/6); O[nm]['카본 옆판 창·홈 x 172'] = dict(Nm=round(m, 1), MPa=round(s_), sf=round(SIG/s_, 1))
    fl('날개 당김 3.8 g (펼친 양력)', P3, f3); da = ail_lift(ys, p); f4 = f3*2.5/3.8; f4[:2*len(ys),2] += np.repeat(da, 2)*np.tile([1, -1], len(ys)); fl('2.5 g + 에일러론 25도 끝까지 (100 km/h)', P3, f4); mot = np.array([(x, s*p['boom_y'], 90) for x in (p['xf'], p['xr']) for s in (1, -1)])/1e3; T1 = 4.644*land.g0
    fl('앞 모터 100 %, 뒤 0', mot, np.array([[0, 0, T1]]*2+[[0, 0, 0]]*2)); fl('네 모터 80 %', mot, np.array([[0, 0, 1.86*7.0285*land.g0/4]]*4))
    g = np.radians(p['tail']['G']); S1 = p['tail']['b']*(p['tail']['cr']+p['tail']['ct'])/2e6; Fv = .5*1.225*(100/3.6)**2*S1*.8; Lb = p['tail']['b']*.45/1e3; m1 = 2*Fv*np.cos(g)*.61; tb = p['tube']
    O['꼬리 양력 100 km/h, CL 0.8'] = {'꼬리관 뿌리': dict(Nm=round(m1, 1), MPa=round(m1*1e3/Zt(tb['D'], tb['d'])), sf=round(SIG*Zt(tb['D'], tb['d'])/m1/1e3, 1)), 'V 판 뿌리 관 Ø10/8': dict(Nm=round(Fv*Lb, 1), MPa=round(Fv*Lb*1e3/Zt(10, 8)), sf=round(SIG*Zt(10, 8)/(Fv*Lb)/1e3, 1))}
    J = [joints.checks(p, HR['joint_loads'][q], ROOT_W, ROOT_W2) for q in ('3.6', '7.2')]; [a.update(sf72=b['sf']) for a, b in zip(*J)]
    return dict(cases=O, joint_loads=HR['joint_loads'], joints=J[0], hand=joints.hand(p, HR), landing=HR, hub=legs.HUB, freq_Hz={k: round(v['fr'], 1) for k, v in C.items()}, side_kg=dict(core=round(float(pt[(tg == 'core') | (tg == 'tail'),0].sum()), 2), booms=round(float(pt[tg == 'boom',0].sum()), 2), wings=round(float(pt[tg == 'wing',0].sum()), 2)))
def summary(L):      # 자리마다: 3.6 착지 / 7.2 착지 / 비행 가운데 가장 낮은 안전율
    R = []; ks = []; [ks.append(k) for v in L['cases'].values() for k in v if k not in ks and k != '뿌리 비틀림']; g = lambda v: v.get('sf', v.get('sf_시험하중_27Nm')); T_ = list(L['cases'])
    for k in ks:
        q = [(g(L['cases'][n][k]), n, L['cases'][n][k]['Nm']) if k in L['cases'][n] else None for n in T_]; f = [a for a in q[2:] if a]; b = min(f) if f else None; R.append(dict(part=k+(' (시험 하중 27 N·m 와 비교)' if k == '접이 관절' else ''), sf36=q[0] and q[0][0], sf72=q[1] and q[1][0], sf_fly=b and b[0], fly_case=b and b[1], Nm36=q[0] and q[0][2], Nm72=q[1] and q[1][2], **(dict(sf36_200=round(q[0][0]*SIG/SPT['sig'], 2)) if k.startswith(('앞 스파', '뿌리 뒤 핀')) and q[0] else {})))
    L['summary'] = R; return L
EST = dict(mass=7290, reserve_to_max_g=-10, lead_g=6.0, sm_pct=8.0, made='2026-12-31', kind='추정', worst=dict(mass=7317, reserve_to_max_g=-37, lead_g=2.0, what='클램프·FC 받침이 나쁜 경우: 리프트 모터 클램프 11.1 g 이 볼트 없는 값이고, 비행 컨트롤러를 방진 받침으로 되돌릴 때'), best=dict(mass=7275, reserve_to_max_g=5, lead_g=7.0, what='클램프 11.1 g 에 볼트와 너트가 든 값일 때'), by_source_g=dict(슬라이서=2659, 계산=1787, 판매처_값=2039, 추정=798, 잰_것=0), note='cad/balance_try.py 가 items() 를 더한 값 (12-31 낮, 납 빼고 7,284). 굳힌 다리 dee80f1 의 안장 (앞 71.1, 뒤 96.5 g), 뒤 앞쪽 볼트 x 246, L 발 M3 나사와 너트, 다시 잰 카본 판 넓이까지. 한계 7,280 g 을 10 g 넘음. B1 모서리 채움과 CF·CR 두껍게 할 자리 (1~2 g) 는 안 들어감. 잰 것은 없음')
def save(out): out['result']['estimate_now'] = EST; js = json.dumps(out, ensure_ascii=False, indent=1, default=lambda v: v.item()); (G.HERE/'layout.json').write_text(js, encoding='utf8'); (G.HERE/'layout_data.js').write_text('// layout.py 가 만듦. 손으로 고치지 말 것\nwindow.LAYOUT='+js+';\n', encoding='utf8'); return out
def aileron(p, cg, V=70/3.6):
    r = aero.roll(p, cg); d = np.radians(15); pb = -r['Cld']*d/r['Clp']; return dict(y=p['ail'][:2], chord=1-p['ail'][2], Cl_da_per_deg=round(r['Cld']/57.3, 5), roll_deg_s_15deg=round(np.degrees(pb*2*V/2.)), kmh=70)
def main():
    p = json.loads(json.dumps(P)); PK, pk = packing(p); pos = {q['k']: q['c'] for q in PK if 'c' in q}; S, mac, xm = G.ref(); I, M, x, z = balance(p, pos); nt = aero.neutral(p, (x, z)); T = p['tail']; tb = p['tube']
    flex = lambda V: 1/(1+.5*1.225*(V/3.6)**2*T['b']*(T['cr']+T['ct'])/1e6*4.4*np.cos(np.radians(T['G']))**2*.9*.62**2/(2*E_C*It(tb['D'], tb['d'])*1e-12)); npe = lambda e: float(aero.eta(nt, (x, z), e, mac))+p['np_prop']; npd = npe(.9); sm = lambda v, n=npd: (n-v)/mac*100
    margin = dict(eta08=round(sm(x, npe(.8)), 1), eta09=round(sm(x), 1), eta10=round(sm(x, npe(1.)), 1), flex_loss_pct={str(V): round(100*(1-flex(V)), 1) for V in (69, 100)}, eta09_flex100=round(sm(x, npe(.9*flex(100))), 1), eta08_flex100=round(sm(x, npe(.8*flex(100))), 1)); err = []
    for db, dw in itertools.product((-.1, 0, .1), repeat=2):
        J = [dict(q, m=q['m']*(1+(db if q['grp'] == '배터리' else dw if q['grp'] == '껍질' else 0))) for q in I]; m, xx, _ = cg(J); err.append(dict(battery=db, skin=dw, mass=round(m), cg=round(xx, 1), sm=round(sm(xx), 1)))
    r = np.random.default_rng(1); m0 = np.array([q['m'] for q in I]); x0 = np.array([q['x'] for q in I]); e = np.array([q['kind'] == 'est' for q in I]); mm = m0*(1+r.normal(size=(20000, len(I)))*np.where(e, .10, .015)); xx = x0+r.normal(size=mm.shape)*np.where(e, 8., 2.); cgs = (mm*xx).sum(1)/mm.sum(1); mc = np.percentile(cgs, (5, 50, 95)); mcm = np.percentile(mm.sum(1), (5, 95))
    W = M/1e3*9.81; S2 = S/1e6; vs = lambda cl: np.sqrt(2*W/1.225/S2/cl); v = vs(p['clmax']); vc = v*p['cruise']; TR = []
    for V in (vc, 80/3.6, 95/3.6):
        CL = 2*W/1.225/S2/V**2; cmt = -W/11.*(p['thrust_z']-z)/(.5*1.225*V*V*S2*mac); t = aero.trim(p, (x, z), CL, cmt); TR.append(dict(kmh=round(V*3.6), CL=round(CL, 2), alpha=round(t['al'], 1), elevon=round(t['de'], 1)))
    mid = (p['xf']+p['xr'])/2; fr = (p['xr']-x)/(p['xr']-p['xf']); out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), script='concept_thin/layout.py', inputs=p, offset_old_minus_sketch=OFF, geometry=dict(S_dm2=round(S/1e4, 2), mac=round(mac, 1), body_t=66.0, body_len=480), stations=G.ST.tolist(), foil=dict(U=G.U.round(5).tolist(), up=G.SDU.round(5).tolist(), lo=G.SDL.round(5).tolist()),
        calibration=dict(old_wing_g=round(OLD_WING, 1), k_wing=round(K_WING, 3), old_body_g=round(OLD_BODY, 1), body_g_m2=round(BODY_GSM*1e6)), items=I, shape=dict(nose=G.NOSE, spine=G.SPINE, pod=G.POD, hub=dict(x=G.HUB_X, y=G.HUB_Y), spine_end=G.SPINE_END, saddle_y=G.SAD_Y),
        result=dict(mass=round(M), est_pct=round(100*sum(q['m'] for q in I if q['kind'] == 'est')/M), cg=[round(x, 1), round(z, 1)], motor_mid=mid, mid_offset=round(mid-x, 1), hover_front_pct=round(fr*100, 1), hover_front_g=round(M*fr/2), hover_rear_g=round(M*(1-fr)/2), np=round(npd, 1), np_detail={k: round(float(q), 4) for k, q in nt.items()}, sm=round(sm(x), 1), margin=margin, errors10=err, mc_cg=[round(q, 1) for q in mc], mc_sm=[round(sm(q), 1) for q in mc[::-1]], mc_mass=[round(q) for q in mcm], reserve_to_max_g=round(p['wmax']-M),
            wing_loading_g_dm2=round(M/(S/1e4), 1), stall_kmh=round(v*3.6, 1), cruise_kmh=round(vc*3.6, 1), trim=TR), aileron=aileron(p, (x, z)), battery_cases=bat_cases(p), currents=perf.currents(M), wires=wire_mass(p), packing=PK, packing_info=pk, discs=discs(p), perf=perf.run(p, M, S/1e6), loads=loads(p, I))
    summary(out['loads']); return save(out)
if __name__ == '__main__':
    import sys
    if '--resum' in sys.argv: o = json.load(open(G.HERE/'layout.json', encoding='utf8')); p = json.loads(json.dumps(P)); o['inputs'] = p; o['packing'], o['packing_info'] = packing(p); o['discs'] = discs(p); o['perf'] = perf.run(p, o['result']['mass'], G.ref()[0]/1e6); o['currents'] = perf.currents(o['result']['mass']); summary(o['loads']); save(o)
    else: main()
