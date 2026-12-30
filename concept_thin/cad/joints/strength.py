"""출력물·접착·나사 손 검산 -> out/strength.json. 하중은 layout.json loads.joint_loads (착지 3.6 km/h 가 합격선, 7.2 km/h 는 참고). python strength.py
세기 (가정, 시험 아님, concept_thin/joints.py 와 같음): PLA 20 MPa, 층 사이 전단 11.4, 에폭시-PLA 5 에 반만 붙고 가장자리 2배 = 1.25. 고리 휨 0.16 F R.
바깥 날개 휨은 비행 3.8 g (y 411 에서 12.7 N·m, 감사 값) 이 착지보다 커서 그것을 씀. 다른 자리의 3.8 g 하중은 1.245배 해도 착지보다 작음.
합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 1.8 / 접착 2.0 / 카본 2.0"""
import json, pathlib, datetime, numpy as np
H = pathlib.Path(__file__).resolve().parent; JL = json.load(open(H.parents[1]/'layout.json', encoding='utf8'))['loads']['joint_loads']; C = json.load(open(H/'params.json', encoding='utf8')); JL['3.6']['outer'] = max(JL['3.6']['outer'], 10.4*12.7/10.2); PLA, SH, EP, CB = 20., 11.4, 1.25, 200.; R = []; FC = C['wing']['face']; F5 = C['wing']['face155']; HR = json.load(open(H/'out/hub_ring.json', encoding='utf8'))['rows']      # 막는 면 두께, STEP 에서 잰 살 (wall_check.py), 붐 고리 진짜 단면 풀이
import hashlib; WJ = json.load(open(H/'out/wall.json', encoding='utf8')); WL = {f"{q['seat']} {q['part']}": q for q in WJ['rows']}; old = [p for p, h in WJ['sha'].items() if hashlib.sha256((H/f'step/{p}.step').read_bytes()).hexdigest()[:16] != h]
if old: raise SystemExit(f'살을 잰 뒤에 부품이 바뀜 {old}: 먼저 wall_check.py')
USED = {}
def w(design, *seats, key='min_dir'):      # 쓰는 살 = 보강 설계값과 STEP 에서 잰 살 가운데 작은 것. 잰 것보다 두껍게 쓸 수 없음
    m = min(WL[q][key] for q in seats); t = min(design, m); [USED.__setitem__(q, dict(used=t, design=design, real=WL[q][key])) for q in seats]; return t
def a(part, what, f, lim, need, note=''):      # f(하중) -> MPa 또는 N, N·m (한계와 같은 단위)
    s, s2 = f(JL['3.6']), f(JL['7.2']); R.append(dict(part=part, check=what, load=round(float(s), 2), limit=round(lim, 2), sf=round(lim/s, 2), need=need, ok=bool(lim/s >= need), sf72=round(lim/s2, 2), note=note))
ring = lambda F, d, t, L: .16*F*(d+t)/2/(L*t*t/6)
r0, r1 = C['hub']['rings']; Lr = min(r0[1]-r0[0], r1[1]-r1[0]); sp = np.mean(r1)-np.mean(r0); Fb = lambda D: D['ring']      # 12-28 감사로 고침: 예전 110 N (끝 휨 / 간격) 은 허브 끝 전단을 빼먹음. ring_load.py 가 다시 구한 값
RG = json.load(open(H/'out/ring_load.json', encoding='utf8')); [JL[k].__setitem__('ring', max(RG[k]['front_N'], RG[k]['rear_N'])) for k in ('3.6', '7.2')]
a('C3', f'붐관 (덧관 겉) 접착, 고리 {Lr:.0f} mm 2개, 간격 {sp:.0f}', lambda D: 2*Fb(D)/(np.pi*25*Lr), EP, 2.)
R += [dict(part='C3', check=c, load=None, limit=None, sf=v, need=n, ok=v >= n, sf72=None, note=t) for c, v, n, t in (('붐 뒤 고리, 층 사이 당김 (감사의 입체 풀이, 204 N)', 1.96, 1.8, '옛 줄 1.85 (평면 풀이, 110 N) 는 거둠: 하중이 틀렸고 그 평면 풀이는 고리를 잡아 주는 벽을 안 셈. 앞 고리는 5.6 이상'),)]
def c3p(k, sel):      # c3_polar.py 의 고운 격자들 (0.6, 0.5) 에서 가장 낮은 값: 재료별 (2 mm 공 / 2 mm 상자 가운데 낮은 쪽, 가장 센 한 칸)
    o = {}
    for h in ('08', '06', '05'):
        f = H/f'out/c3p_new_{k}R{h}.json'
        if f.exists():
            for q in json.load(open(f, encoding='utf8'))['rows']:
                if sel(q):
                    for m, v in q['res'].items(): o.setdefault(m, {}).setdefault(h, []).append((min(x for x in (v['ball'], v['box']) if x), v['cell']))
    return {m: {h: (min(a for a, _ in v), min(b for _, b in v)) for h, v in d.items()} for m, d in o.items()}
def c3r(chk, need, d, i, note):      # 판정은 고운 두 격자 (0.6 과 0.5), 0.8 은 적기만
    v = min(q[i] for h, q in d.items() if h != '08'); R.append(dict(part='C3', check=chk, load=None, limit=None, sf=v, need=need, ok=v >= need, sf72=None, note=note+'. 격자 '+', '.join(f"0.{h[1]}: {q[i]:.2f}" for h, q in d.items())))
for M_ in (16., 19.1):
    for pr, pn_ in (('그대로', '틈 0~0.2'), ('0.5배', '둥글림이 절반만 나옴'), ('1.5배', '둥글림이 1.5배로 나옴'), ('풀로 참', '떨어진 풀이 입구를 다 메움')):
        d = c3p('s', lambda q: q['M'] == M_ and q['prof'] == pr)
        for m, n_ in (('눌림', 1.8), ('당김', 1.8), ('층 당김', 1.5)):
            for i, u, n__ in ((0, '2 mm 평균', n_), (1, '가장 센 한 칸', 1.2)): c3r(f'바깥 스파 구멍 y 411 (입구 둥글림), 휨 {M_:g} N·m, 풀 없음, {pn_}: {m}, {u}', n__, d[m], i, 'c3_polar.py, 위아래. 평균은 2 mm 공과 2 mm 상자 가운데 낮은 쪽'+(f" (상자만 보면 {min(q['res'][m]['box'] for h in ('06', '05') for q in json.load(open(H/f'out/c3p_new_sR{h}.json', encoding='utf8'))['rows'] if q['M'] == M_ and q['prof'] == pr):.2f})" if not i else ''))
    c3r(f'**못 미침 (열린 채 둠)**: 바깥 스파 구멍 풀이 다 붙어 있을 때 입구 쪽 풀, 휨 {M_:g} N·m', 2., c3p('g', lambda q: q['M'] == M_)['풀'], 0, '풀 5 MPa 가정. 입구부터 풀이 떨어질 수 있음. 떨어진 뒤가 위의 풀 없음 줄')
a('C3', f"안쪽 스파 고리 벽 {(t1 := w(3.3, *[f'안쪽 스파 y 382~391 {q} C3I_R' for q in ('위', '앞', '뒤')], '안쪽 스파 y 391~409 C3O_R')):g}, 길이 26", lambda D: ring(D['boom']*1e3/79+60, 20, t1, 26), PLA, 1.8, '79 = layout 의 받침 간격. 손 공식은 고리만 셈'); [c3r(f'안쪽 스파 고리, 입체 풀이 (받침 힘 267.6 N): {m}', n_, c3p('i', lambda q: True)[m], 0, 'c3_polar.py inner, 힘이 고르게/안쪽 끝/바깥 끝, 위아래') for m, n_ in (('당김', 1.8), ('눌림', 1.8), ('층 당김', 1.5))]; a('C3', '바깥 스파 접착 (길이 65, 휨을 길이 안 짝힘으로)', lambda D: 6*D['outer']*1e3/(65**2*16)/2, EP, 2.); a('C3', f"바깥 스파 고리 벽 {(t2 := w(3.15, '바깥 스파 y 380~391 C3I_R', '바깥 스파 y 391~411 C3O_R')):g}, 길이 30", lambda D: ring(D['outer']*1e3/136+40, 16, t2, 30), PLA, 1.8, 'layout 의 간격 136')
# 이음면: 넓이 A (겉 테두리 안), 실제 살 넓이 N, 둘레 4 mm 가운데 넓이, 앞뒤 끝까지 r. 막는 면이 단단한 판 (꽉 채운 0.8 mm 이상, y 355·391) 이면 풀이 면 전체로 돌림을 받음: tau = T r / Jp
import sys; from jwing import wsec
from shapely.geometry import Polygon
def secp(y): p, q = wsec(y); return Polygon(np.vstack([p[:, [0, 2]], q[::-1][:, [0, 2]]]))
def jp(p): x0, z0, x1, z1 = p.bounds; X, Z = np.meshgrid(np.arange(x0, x1, .5), np.arange(z0, z1, .5)); import shapely; k = shapely.contains_xy(p, X, Z); cx, cz = p.centroid.x, p.centroid.y; r2 = (X[k]-cx)**2+(Z[k]-cz)**2; return r2.sum()*.25, r2.max()**.5, np.abs(X[k]-cx)[X[k] > cx].sum()*.25, z1-z0
Vh = {'C2/C3 y 355': (136., 15.9+10), 'C3 두 쪽 y 391': (112., 17.4+10)}      # 구멍 곁까지 훑은 가장 나쁜 자리 = 에일러론 통로 (x 254~256). 뒤 수 = 살 높이 + 통로 벽 두 줄 1 mm 씩 x 깊이 4 를 0.8 판으로 바꾼 10. 앞 수 = 비틀림 28.3 일 때 N
for n, k, y, t, net in (('C2/C3 y 355', 'T', 355., FC, (7.26e6, 115.2)), ('C3 두 쪽 y 391', 'T', 391., .8, (1.67e7, 148.)), ('C3/날개 y 411', 'outer', 411., .4, None)):
    p = secp(y); Am = p.buffer(-2).area; J, rm, S, hh = jp(p); J, rm = net or (J, rm); note = '비틀림만. 굽힘은 스파가 받음. 면 전체에 풀칠해야 함'
    if t < .5: a(n, '맞댐 접착: 둘레 4 mm 띠만 셈', lambda D, k=k, Am=Am: D[k]*1e3/(2*Am)/4., EP, 2., note); a(n, '막는 면 (두 층 0.4) 면 안 전단', lambda D, k=k, Am=Am, t=t: D[k]*1e3/(2*Am)/t, SH, 1.5)
    else: a(n, f'맞댐 접착: 면 전체 (막는 면 꽉 채운 {t:g} mm, 출력물 단면에서 잰 Jp)', lambda D, k=k, J=J, rm=rm: D[k]*1e3*rm/J, EP, 2., note+f'. 둘레 4 mm 띠만 세면 {EP/(JL["3.6"][k]*1e3/(2*Am)/4):.2f}'); V, h = Vh[n]; a(n, f'막는 면 {t:g} 의 세로 전단 (겉껍질이 위아래 살)', lambda D, k=k, V=V, h=h, t=t: 1.1*V*D[k]/28.3/(h*t), SH, 1.5, '스파·봉 둘레 덩어리 밖에서 가장 큰 곳, 출력물 단면을 따라 훑은 값')
    if '391' not in n: a(n, '맞춤 봉 Ø4 만 (접착 없다고 봄, 간격 130, 물림 12)', lambda D, k=k: D[k]*1e3/130/(4*12), PLA, 1.8, 'y 411 은 봉 1개 + 스파' if '411' in n else '')
OE = [q for q in json.load(open(H/'out/ospar_edge.json', encoding='utf8'))['rows'] if q['pad'] == f"{C['hub']['pad411']:g}x{C['hub']['pad411_t']:g}"+('_f{:g}x{:g}'.format(*C['hub']['ospar_flare']) if C['hub'].get('ospar_flare') else '') or q['e'] in (355, 412)]
for M_ in (17.6, 19.1):
    for e_, nm in ((355, 'C3 바깥 스파 뿌리 면 y 355'), (412, 'W1 바깥 스파 구멍 끝 y 411 (바깥 날개 쪽)')):
        G_ = [q for q in OE if q['e'] == e_ and q['M'] == M_ and (q['h'] < .65 or e_ == 412)]; [R.append(dict(part=nm, check=f'휨 {M_} N·m 을 관 두 개가 다 나름 (맞댄 면 풀 없음): {w_}', load=None, limit=None, sf=min(q[k_] for q in G_), need=n_, ok=min(q[k_] for q in G_) >= n_, sf72=None, note='ospar_edge3d.py, 두 방향, 구멍에 풀 있음/없음/틈. 격자 '+', '.join(f"{h_:g}: {min(q[k_] for q in OE if (q['e'], q['M'], q['h']) == (e_, M_, h_)):.2f}" for h_ in sorted({q['h'] for q in OE if q['e'] == e_}))+'')) for w_, k_, n_ in (('살 2 mm 평균', 'sf_avg2', 1.8), ('살 가장 센 한 칸', 'sf_cell', 1.2), ('층 사이 2 mm 평균', 'sf_layer2', 1.5))]
A1, A2 = secp(155.).buffer(-.5).area, secp(355.).buffer(-.5).area
a('C2', '껍질 두 줄 1.0 mm 비틀림 전단 (T, 가장 얇은 y 355)', lambda D: D['T']*1e3/(2*A2), SH, 1.5); a('C2', '껍질 전단 접힘 (받침 간격 35)', lambda D: D['T']*1e3/(2*A2), 5.35*np.pi**2*2700/12/(1-.36**2)*(1/35)**2, 1.5)
# 뿌리 (D안): 비틀림 T 를 스파 (x 207) 와 핀 (x 286) 이 짝힘으로 나름. 핀은 옆판 (y ±31.5) 에 붙은 관 하나이고 날개는 카본 리브 y 115 에서만 닿음. 그래서 날개의 비틀림은 어디서나 T
W, Q7, Q45 = C['wing'], C['c7'], C['c45']; Fp = lambda D: D['T']*1e3/79; T1 = lambda D: D['T']*1e3; Zt = np.pi/32*(14**4-10**4)/14; RB = json.load(open(H/'out/rib.json'))['WING_RIB_carbon2']; Mp = lambda D, y: Fp(D)*(115-y); tn = '허용 400 은 시험 전 가정. iface.json tube_tests 를 통과해야 쓸 수 있음'; yc = Q7['core']['y'][0][1]
a('뿌리 핀', '휨 y 31.5 (옆판), 관만 셈', lambda D: Mp(D, 31.5)/Zt, 400., 2., tn); a('뿌리 핀', f'휨 y {yc:g} (속 봉 끝), 관만', lambda D: Mp(D, yc)/Zt, 400., 2., tn); a('뿌리 핀', '(참고) 허용 200 으로 보면, y 31.5 속에 Ø10 봉 붙임', lambda D: Mp(D, 31.5)/(np.pi/32*14**3), CB, 0.); a('날개 리브', '카본 2 mm 핀 구멍 눌림', lambda D: Fp(D)/(14*2), CB, 2.); a('날개 리브', f"C1 바닥에 접착 (잰 넓이 {RB['area']:.0f}, Jp {RB['J']/1e6:.1f}e6)", lambda D: T1(D)*RB['r']/RB['J'], EP, 2., '턱 가장자리에 기대는 도움은 안 셈')
tf = W['rib_floor_t']; a('C1', f'리브 밑 꽉 찬 바닥 {tf:g} mm 세로 전단 (스파 구멍 자리, 고리 4 mm 와 함께)', lambda D: 1.1*3.76e-3*T1(D)/(15.5*tf+2*w(2.5, '안쪽 스파 y 116~120 C1F_R')*(4-tf)), SH, 1.5); n = 'C1/C2 y 155'; a(n, f'맞댐 접착: 면 전체 (막는 면 꽉 채운 {F5:g} mm, 선·관 구멍 뺀 Jp)', lambda D: T1(D)*161.2/2.834e7, EP, 2., '면 전체에 풀칠해야 함'); a(n, f'막는 면 {F5:g} 세로 전단: 스파 구멍 자리 (고리 4 mm 와 함께)', lambda D: 1.1*3.76e-3*T1(D)/(15.5*F5+2*w(2.2, '안쪽 스파 y 151~155 C1F_R', '안쪽 스파 y 155~160 C2_R')*(4-F5)), SH, 1.5); a(n, f'막는 면 {F5:g} 세로 전단: 구멍 없는 자리 x 220 (높이 33)', lambda D: 1.1*3.7e-3*T1(D)/(33*F5), SH, 1.5); a(n, '맞춤 봉 Ø4 만 (접착 없다고 봄, 간격 144, 물림 12)', lambda D: T1(D)/144/(4*12), PLA, 1.8); a('C1', '껍질 두 줄 1.0 mm 비틀림 전단', lambda D: T1(D)/(2*A1), SH, 1.5)
SB_ = [q for q in json.load(open(H/'out/spar_hub.json', encoding='utf8'))['rows'] if abs(q['flare']-C['hub']['spar_flare']) < .06]; q = min(SB_, key=lambda q: q['mid_sf']); kT = lambda D: D['T']/JL['3.6']['T']; a('C2', f"안쪽 스파 구멍 살 (구멍 y 130~168 넓힘, y 168~230 벽 4줄, 가장 나쁜 y {q['mid_y']:g})", lambda D: PLA/q['mid_sf']*kT(D), PLA, 1.8, 'spar_hub_beam.py + 단면 풀이'); q3 = min(SB_, key=lambda q: q['sf']); a('C3', '안쪽 스파 구멍 입구 (벌린 구멍, 입체 풀이)', lambda D: PLA/q3['sf']*kT(D), PLA, 1.8, 'spar_hub3d.py + spar_hub_beam.py'); a('C2', f"바깥 스파 안쪽 끝 고리 벽 {(t3 := w(3.05, '바깥 스파 안쪽 끝 C2_R')):g}, 길이 20", lambda D: ring(D['outer']*1e3/85+40, 16, t3, 20), PLA, 1.8)
a('날개 잠금', '멈춤 나사 ↔ C1 위쪽 살 (알루미늄 고리 Ø5 x 3.1), 날개를 100 N 으로 당김', lambda D: 100/(5*w(3.1, '날개 잠금 나사 C1A_R')), PLA, 1.8, '손힘 가정'); a('날개 잠금', f"핀 관 구멍 (y {Q7['lock_y']:g}) 눌림 (벽 2, 위쪽만)", lambda D: 100/(3*2), CB, 2., '손힘 가정'); a('날개 잠금', f"마개 접착 (길이 {Q7['plug_L']:g})", lambda D: 2*100/(np.pi*9.7*Q7['plug_L']), EP, 2., '손힘 가정')
def fe_(part, what, sf, need, note=''): R.append(dict(part=part, check=what, load=None, limit=None, sf=round(float(sf), 2), need=need, ok=bool(sf >= need), sf72=None, note=note))
def low(rows, k, at=None): q = min(rows, key=lambda q: q[k]); return q[k], (f"가장 약한 자리 {q[at]}, 격자 {q['h']}" if at else f"격자 {q['h']}")
# C45: 가로 핀 Ø8 두 개 (티타늄), 핀은 옆판과 관에만 닿음 (c45_crack.py, 두 옆판을 옆으로 잡음). 물러지는 풀 (2.5 MPa, 50 J/m2) / 풀이 다 떨어짐 (마찰 0) / 살이 하나도 없음. 격자·방향 가운데 나쁜 쪽
HAVE = all((H/f'out/c45k_{n}.json').exists() for v in Q45['fe'].values() for n in v)
if not HAVE: fe_('C45', '입체 풀이가 아직 없음 (지금 모양으로 다시 풀어야 함)', 0., 1.)
if HAVE:
    K45 = lambda kind: [q for n in Q45['fe'][kind] for q in json.load(open(H/f'out/c45k_{n}.json', encoding='utf8'))['rows']]; soft, crk, pin = K45('soft')+K45('soft_fine'), K45('crack')+K45('crack_fine'), K45('pin')
    WH = (('pla2', 'pla2_at', '살 2 mm 평균'), ('pla_cell', 'pla_at', '살 가장 센 한 칸'), ('layer2', 'layer2_at', '층 사이 2 mm 평균'), ('insert', None, '가장 센 나사의 인서트')); OPEN = '**못 미침 (열린 채 둠)**: '
    for ca, nm in (('up', '착지 위로 51 N·m'), ('down', '착지 아래로 51 N·m'), ('twist44', '비틀림 44 N·m'), ('twist56', '비틀림 56 N·m (풀 허용 3.33 MPa = 여유 1.5)')):
        G2 = [q for q in soft if q['case'] == ca]
        for (k, at, wh), m in zip(WH, (1.7, 1.2, 1.5, 1.8)): v, t = low(G2, k, at); fe_('C45', ('' if v >= m else OPEN)+f'{nm}, 물러지는 풀: {wh}', v, m, t)
    R.append(dict(part='C45', check=OPEN+'비틀림 56 N·m 에서 관 풀 (허용 2.5 = 합격 2.0)', load=None, limit=None, sf=None, need=2., ok=False, sf72=None, note='허용 3.33 (여유 1.5) 에서도 감사 풀이는 두 격자 모두 안 멈추고 번짐 (이 폴더 계산은 물러지는 중에 멈춘 것). 허용 2.5 로 풀면 11 % 가 떨어지고 계속 번졌음 (앞 모양, c45k_v_Gl9)'))
    R.append(dict(part='C45', check=OPEN+'비틀림 69 N·m 에서 풀이 안 떨어지기 (1.2)', load=None, limit=None, sf=None, need=1.2, ok=False, sf72=None, note='풀은 떨어진다고 보고, 핀과 관이 혼자 나름'))
    for cs, nm, mk in ((('twist69', 'twist-69'), '비틀림 69 N·m (양쪽 방향)', (1.2,)*4), (('twist56',), '비틀림 56 N·m', (1.8, 1.2, 1.5, 1.8)), (('twist53',), '비틀림 53 N·m', (1.,)*4), (('down',), '착지 아래로 51 N·m', (1.8, 1.2, 1.5, 1.8))):
        G2 = [q for q in crk if q['case'] in cs]
        for (k, at, wh), m in zip(WH, mk): v, t = low(G2, k, at); fe_('C45', ('' if v >= m else OPEN)+f'{nm}, 풀이 다 떨어지고 핀이 판에서 0.1 mm 헐거움: {wh}', v, m, t)
    for cs, nm, hand, rq in (('twist69', '비틀림 69 N·m', 326, 1.2), ('twist56', '비틀림 56 N·m', 326*56/69, 2.), ('down', '착지 아래로 51 N·m', None, 2.)):
        PN = [p_ for q in pin if q['case'] == cs for p_ in q['pins']]; mm_, vv = max(p_['bend_MPa'] for p_ in PN), max(p_['V'] for p_ in PN); T_f = 69 if '69' in cs else 56
        fe_('C45 핀', f'Ø8 티타늄 Gr5 휨, {nm}, 풀도 살도 없음: 입체 풀이', 830/mm_, rq, '항복 830 (재질 표준값, 산 봉은 확인 안 됨)'); fe_('C45 핀', f'Ø8 티타늄 Gr5 전단, {nm}, 풀도 살도 없음', 480/(4/3*vv/(np.pi/4*64)), rq, '전단 480 = 항복의 0.58')
        if not hand: continue
        fe_('C45 핀', f'Ø8 티타늄 Gr5 휨, {nm}, 풀도 살도 없음: 손 계산 (판 바깥 면에서 받침)', 830/hand, rq)
        for v_, w_ in ((1.15, '뒤 핀 구멍 둘레 당김, 2 mm 상자 (감사 풀이)'), (.86, '뒤 핀 구멍 전단, 2 mm 상자 (감사 풀이)'), (1.50, '핀이 미는 둘레 눌림 (벽 두께 평균)')): v = {(1.15, 69): .94, (.86, 69): .70}.get((v_, T_f), v_*56/T_f); fe_('C45 꼬리관 벽', ('' if v >= rq else '**못 미침 (열린 채 둠)**: ')+f'{w_}, {T_f} N·m, 풀 없음', v, rq, 'tube_hole.py. 둘레 세기 60 은 가정. 예비 토막 비틀기 시험 (112 N·m) 이 판정')
M = 50*140.; a('C6', '꼬리관 접착 (길이 61) 비틀림', lambda D: 2*50*130/(np.pi*28**2/2*61), EP, 2., '손 50 N'); a('C6', '두 쪽 붙임면 (잰 넓이 3260 가운데 절반만 셈)', lambda D: 2*(M/42*1.5)/1630, EP, 2., '손 50 N'); a('C6', '꼬리관 접착 (길이 61) 휨: 미끄럼 관에 89 N + 마찰', lambda D: 6*(89*120+53.4*53)/61**2/(np.pi*14), EP, 2., '관 끝에서 고리 전단으로 넘어감'); a('C6', '맞춤 핀 Ø4 돌림 눌림 (팔 30, 물림 20)', lambda D: 50*100/30/(4*20)*2, PLA, 1.8, '손 50 N'); a('C6', 'V 판 빠짐: M3 구멍 눌림', lambda D: 50/(2*8*3), PLA, 1.8, '손 50 N')
# V 판 봉 소켓: 카본 가셋 두 장이 좌우 휨을 이음 (c6_gusset.py, 두 격자·두 방향·틈 두 가지 가운데 가장 나쁜 값)
K6 = lambda kind: [q for n in C['pod']['fe'][kind] for q in json.load(open(H/f'out/c6b_{n}.json', encoding='utf8'))['rows']]; full, gone = K6('glue'), K6('gone')
for c in ('비행 대칭', '비행 반대칭 (러더)', '비행 한쪽만', '착지 3.6 대칭', '손 50 N 한쪽'):
    hand = '손' in c; G2 = [q for q in full if q['case'] == c]; nd = lambda m: 1. if hand else m
    for k, at, wh, m in (('pla2', 'pla2_at', '살 2 mm 평균', 1.8), ('pla', 'pla_at', '살 가장 센 한 칸', 1.2), ('layer2', 'layer2_at', '층 사이 2 mm 평균', 1.5)): v, t = low(G2, k, at); fe_('C6', f'V 봉 소켓, {c}: {wh}', v, nd(m), t)
    for k, wh in (('25', '판 풀, 판 한 면 25 mm2 평균'), ('덧관25', '덧관 풀, 25 mm2 평균')): fe_('C6', f'V 봉 소켓, {c}: {wh}', min(q['patch'][k] for q in G2), nd(2.), '풀 두께 판 0.25, 덧관 0.15 mm, 허용 2.5 MPa')
    fe_('C6', f'V 봉 소켓, {c}: 카본 판', 200/max(q['plate_MPa'] for q in G2), nd(2.)); fe_('C6', f'V 봉 소켓, {c}: 카본 덧관 (둘레 방향 세기 60 가정)', 60/max(q['sleeve_MPa'] for q in G2), nd(2.))
    G2 = [q for q in gone if q['case'] == c]
    if G2 and not hand:
        for k, at, wh, m in (('pla2', 'pla2_at', '살 2 mm 평균', 1.), ('layer2', 'layer2_at', '층 사이 2 mm 평균', 1.), ('pla', 'pla_at', '(살펴볼 자리) 살 한 칸', 0.), ('layer', 'layer_at', '(살펴볼 자리) 층 사이 한 칸', 0.)): v, t = low(G2, k, at); fe_('C6', f'V 봉 소켓, {c}, 판 넓은 면 풀만 떨어짐 (테두리는 붙은 채): {wh}', v, m, t)
fe_('C6', 'V 봉 소켓, 비행 반대칭 (러더), 앞 판이 통째로 떨어짐 (적어만 둠): 살 2 mm 평균', .79, 0., '감사가 구한 값 (2026-12-28). 1.0 아래라서 만든 것마다 매달기 시험을 한다')
# 꼬리 미끄럼 관 Ø10/8 하나 (가운데): 위로 89 N + 앞뒤 마찰 0.6 배 (나쁜 쪽). 나오는 자리 (960.2, 38) 에서 땅 (985, 0) 까지. 물림 23.5 중 온 둘레 20 만 셈
Ms = 89*24.8+53.4*38; Fs = np.hypot(89, 53.4); Zs = np.pi/32*(10**4-8**4)/10
a('C6 미끄럼 관', 'Ø10/8 카본관 휨 (나오는 자리)', lambda D: Ms/Zs, CB, 2., '마찰이 나쁜 쪽일 때'); a('C6 미끄럼 관', '구멍 PLA 눌림', lambda D: 6*(Ms+Fs*8)/(10*20**2)+Fs/(10*20), PLA, 1.8); a('C6 미끄럼 관', '접착, 축 힘', lambda D: 2*Fs/(np.pi*10*20), EP, 2.); a('C6 미끄럼 관', '속 끝을 껍질로 잇는 판 2.4 mm 전단', lambda D: (Ms+Fs*8)/13.3/(2*12*2.4*w(1., 'C6 미끄럼 관 판 C6_R')), SH, 1.5)
N, mu = 500., .15; slip = mu*N*2*4*12.5/1e3
for c, m in (('손으로 옆으로 50 N, 프롭 높이 48', 50*.048), ('착지 7.2 km/h 14.1 g', .19*9.81*14.1*.048), ('자이로', .95)): a('모터 받침', '클램프가 관에서 도는 미끄럼 (마찰만, N·m): '+c, lambda D, m=m: m, slip, 2., f'볼트 {N:.0f} N, 마찰 {mu} 가정. 에폭시 막은 덤')
a('모터 받침', '카본 판 3 mm 휨 (추력 38 N + 손 2.4 N·m)', lambda D: (38/2*4.5+2400/34*4.5)/(41*9/6), CB, 2.); a('접이 관절', '휨 (N·m), 27 N·m 매달기 시험을 통과한다고 볼 때', lambda D: 5.9 if D is JL['3.6'] else 12.2, 27., 2., '27 은 시험할 값이지 제품 세기가 아님')
b = json.load(open(H/'out/boom_slot.json', encoding='utf8')); [R.append(dict(part='붐 선 구멍', check=q['case'], load=q['nominal_MPa'], limit=200., sf=q['sf_ellipse'], need=2., ok=q['sf_ellipse'] >= 2, sf72=None, note=f"5.8 을 그대로 곱하면 {q['sf_round']}")) for q in b['cases']['채택: 덧관 28/26 + 타원 22x7'] if '7.2' not in q['case']]; R.append(dict(part='붐 덧관', check=f"접착 (한쪽 {(C['hub']['sleeve']['L']-22)/2:g} mm), 손 50 N", load=None, limit=None, sf=b['sleeve']['bond_sf'], need=2., ok=b['sleeve']['bond_sf'] >= 2, sf72=b['sleeve']['bond_sf_land']['7.2'], note='7.2 km/h 착지는 부서져도 되는 경우: 덧관 풀이 떨어질 수 있음')); R.append(dict(part='붐 덧관', check='접착, 착지 3.6 km/h', load=None, limit=None, sf=b['sleeve']['bond_sf_land']['3.6'], need=2., ok=b['sleeve']['bond_sf_land']['3.6'] >= 2, sf72=None, note=''))
def _sec(T_, d):      # 가로 구멍 (y 쪽 두 벽) 을 뺀 관들의 면적 모멘트: 위아래, 옆
    th = np.linspace(-np.pi, np.pi, 20001)[:-1]; o = np.zeros(2)
    for D, di in T_: r = (D+di)/4; w = (D-di)/2*r*2*np.pi/len(th)*(abs(r*np.sin(th)) > d/2); o += [((r*np.sin(th))**2*w).sum(), ((r*np.cos(th))**2*w).sum()]
    return o
for wh, T_, d, Mv, Ms in (('앞 핀 (x 236)', [(28, 26), (26, 24), (24, 22)], 8., 9.5, 4.6), ('뒤 핀 (x 310)', [(28, 26), (26, 24), (24, 22)], 8., 51., 0.)):      # 앞: 관 앞 끝에서 13 mm 라 휨이 작음 (받는 힘 680 N x 13 mm, 옆 330 N x 13 mm: 위쪽 한계)
    Iv, Is = _sec(T_, d); fe_('꼬리관', f'{wh} 구멍 Ø{d:g} 가장자리, 휨 {Mv:g} N·m', 200/(5.8*Mv*1e3*d/2/Iv), 2., '집중 5.8 (가정, 나쁜 쪽)')
    if Ms: fe_('꼬리관', f'{wh} 구멍 Ø{d:g} 가장자리, 옆 휨 {Ms:g} N·m', 200/(5.8*Ms*1e3*(14**2-(d/2)**2)**.5/Is), 2., '집중 5.8 (가정, 나쁜 쪽). 꼬리 끝 옆 50 N')
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R, walls=USED), open(H/'out/strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for q in R: print('  ' if q['ok'] else '!!', q['part'], '|', q['check'], '|', q['load'], '/', q['limit'], '| SF', q['sf'], '>=', q['need'], '| 7.2:', q['sf72'])

print('쓴 살 (설계값, 잰 값):'); [print('  ', k, v) for k, v in USED.items()]
