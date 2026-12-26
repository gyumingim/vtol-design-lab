"""얇은 몸통 배치·무게중심 계산 한 벌. python layout.py -> layout.json + layout_data.js (index.html 이 읽음)
좌표: 3D 보기 (x 뒤쪽 +, z 위 +, mm). 옛 표 x = 보기 x + 63.975 (리프트 모터 -131.025/663.975 ↔ -195/600, 날개 앞전 210.4 ↔ 146.4 로 두 번 확인)."""
import json, datetime, itertools, numpy as np, geom as G, aero, land, joints, perf, glass, legs
from pack import packing, plate_h, wire_mass
OFF = 63.975; RHO_PLA, RHO_C = 1.24e-3, 1.55e-3
P = dict(
    tail=dict(G=36., xr=850., cr=160., xt=900., ct=120., b=360., z=52., inc=-1.),     # 옛 V 판 = 42도, 140x340. 밑그림 = 46도, 297
    xf=-210., xr=625., boom_y=391., boom_z=48., joint=(-8., 440.), prop_r=228.6, prop_z=102.,
    nose=-72., nose_prop=-104., nose_r=165.1, thrust_z=69., motor_d=43., motor_l=52.,
    bat=(135., 52., 43.), bat_x=64., bat_z=74., bat_g=617., bat2=(136., 56., 45.), gps_x=370., esc_x=(140., 250.), bat_cases=[('VEGA 617 g (판매처 값)', (135., 52., 43.), 617., 64.), ('VEGA 가 740 g 이면', (135., 52., 43.), 740., 64.), ('VEGA 740 g, 맨 뒤', (135., 52., 43.), 740., 79.), ('예비 EX-C40 711 g', (136., 56., 45.), 711., 79.), ('VEGA 617 g + 32 g GPS (Holybro M10)', (135., 52., 43.), 617., 64., 32.)], spar=(207., 73.5), split=110., ballast=0., ballast_x=None,
    outer=dict(D=16., d=14., a=(230., 301., 74.), b=(282., 904., 72.3)),      # 바깥 스파: 안쪽 스파 뒤에 나란히 겹쳐 y 301~451 을 두 받침 (y 308, 444) 으로 묶음. 4.8도 뒤로
    pin=dict(D=14., d=10., x=286., z=72., y0=26., y1=228.),                    # 뿌리 뒤 핀
    tube=dict(D=28., d=26., x0=222., x1=895., z0=77.),                        # 꼬리관
    plate=dict(y=31.5, t=2., x0=-38., x1=334.),                               # 카본 옆판 2장 (배터리 양옆)
    gleg=dict(root=[(-18., 36., 14.), (255., 36., 14.)], foot=[(-20., 330., -262.), (440., 330., -262.)], t=6.4, b=17.5, sleeve=.3, layers='1.27 mm 4장 + 1.02 mm 1장 (에폭시 0.3 mm)', E=40e3, clamp=45., shoe_g=10., brk_N=250.),      # 유리섬유 판다리: 나오는 자리, 발 자리 (앞, 뒤)
    legs=(-18., 255.), foot=(-20., 440.), foot_y=330., foot_z=-262., hub_x=(137., 307.), np_prop=-3.4, flex=6., ail=(560., 960., .75), clmax=1.2, cruise=1.3, wmax=7280., skin=2., gap=3.)
ROOT_W, ROOT_W2 = 1.0, 1.0      # 날개 뿌리 (y 110~411) 껍질 두께 mm (두 줄)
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
# ---- 무게 표 ----
def items(p, pk):
    I = []; T = p['tail']; g = np.radians(T['G']); xf, xr, by, bz = p['xf'], p['xr'], p['boom_y'], p['boom_z']; sx, sz = p['spar']; tb, pn, ou = p['tube'], p['pin'], p['outer']
    def a(n, m, x, z, src, k='old', grp='기타'): I.append(dict(n=n, m=round(float(m), 1), x=round(float(x), 1), z=round(float(z), 1), src=src, kind=k, grp=grp))
    def o(pat, x, z, n=None, k=None, grp='기타', f=1.): q = old(pat); s = q['src']; a(n or q['n'], q['m']*f, x, z, '옛 표: '+s, k or ('slice' if '3mf' in s else 'spec' if ('제조사' in s or '판매' in s) else 'est' if '추정' in s else 'calc'), grp)
    B, W = G.seg(0, p['split']), G.seg(p['split'], 1000)
    a('출력 몸통 껍질 (뚜껑 포함)', 2*B['wet']*BODY_GSM, B['xwet'], G.ZW+2, f'새로 셈: 겉넓이 x {BODY_GSM*1e6:.0f} g/m2 (옛 몸통 조각을 저울 대신 슬라이서로 잰 값)', 'est', '껍질')
    a('출력 날개 ×2 (에일러론 포함)', _raw(W)*K_WING, (W['wet']*.5*W['xwet']+W['vol']*.05*W['xvol'])/(W['wet']*.5+W['vol']*.05), G.ZW+4, f'새로 셈: (벽 0.5 mm + 자이로이드 5 %) x {K_WING:.2f} (옛 날개로 맞춤)', 'est', '껍질')
    xs = np.arange(p['plate']['x0'], p['plate']['x1']+1, 4.); hh = np.array([plate_h(x, p['plate']['y'])[1]-plate_h(x, p['plate']['y'])[0] for x in xs]); a('카본 옆판 2 mm ×2 (새로)', 2*np.trapezoid(hh, xs)*2*RHO_C*.82, (hh*xs).sum()/hh.sum(), 73, '계산 (창과 홈 18 % 뺌)', 'calc'); a('옆판 아래 귀 (다리 뿌리 자리, 앞 39×46·뒤 62×55) ×2', 2*2*(39*46+62*55)*RHO_C, 165, 24, '계산', 'calc'); a('옆판 덧판 2 mm ×2 (x 135~232, 창·스파 구멍 둘레)', 2*2*(65*30+32*37)*RHO_C*.85, 220, 78, '계산 (구멍 15 % 뺌)', 'calc')
    a('배터리 받침 턱·끈 다리·멈춤·당김 끈', 34, pk['battery'][0], 50, '추정 (옆판이 받침판을 대신함)', 'est'); a('꼬리관 받침 ×2 (옆판 사이, 양옆 볼)', 56, 277, 75, '추정', 'est'); gl = p['gleg']; a('다리 뿌리 블록 앞 (38×59×48, 살 35 %)', 38*59*48*.35*RHO_PLA, gl['root'][0][0], 24, '계산 (치수), 살 비율은 추정', 'est', '다리'); a('다리 뿌리 블록 뒤 (60×59×56, 살 20 %)', 60*59*56*.20*RHO_PLA, gl['root'][1][0]+5, 28, '계산 (치수), 살 비율은 추정', 'est', '다리'); a('다리 뿌리 M4×70 알루미늄 볼트·너트 ×8', 28, 120, 26, '계산: 하나 3.5 g', 'calc', '다리'); a('다리 뿌리 배 덮개 2개', 18, 125, 15, '추정: PLA 0.8 mm', 'est', '다리'); a('뒤 판다리 유선형 싸개 2개', 16, 345, -120, '추정: PET 필름 + 살', 'est', '다리'); a('작은 뚜껑 2개 (전원 플러그, 비행 컨트롤러)·부품 받침', 20, 140, 90, '추정', 'est'); a('꼬리관 매끈한 덮개', 12, 325, 72, '추정', 'est')
    Wr = G.seg(p['split'], 411); a('출력 날개 뿌리 껍질 한 줄 더 (y 110~411)', 2*Wr['wet']*(ROOT_W-.5)*RHO_PLA, Wr['xwet'], G.ZW+4, '계산', 'calc', '껍질'); a('배터리 끈·폼·자석', 14.5, pk['battery'][0], 66, '옛 표: 추정', 'est'); a('몸통 조각 이음고리·맞춤봉', 20, 150, 66, '추정', 'est')
    o('출력 날개 클램프', pn['x'], 70); a('뿌리 카본 리브 2 mm ×4 (스파와 핀을 함께 묶음, y 105·115)', 4*120*23*2*RHO_C*.95, 250, 72.5, '계산', 'calc'); o('출력 스파 부싱', sx, sz)
    nx = p['nose']; o('앞 모터 AT3520', nx, p['thrust_z'], k='spec'); a('앞 프롭 APC 13×8E', 31, p['nose_prop'], p['thrust_z'], '추정 (13×6.5E 가 1.06 oz)', 'est'); o('스피너', p['nose_prop']-9, p['thrust_z'])
    o('출력 코 모터 받침', nx+39.5, p['thrust_z']); o('출력 모터 어댑터', nx+28, p['thrust_z']); o('모터 나사', nx+28, p['thrust_z']); a('출력 코 모터 둥근 덮개', 15, nx, p['thrust_z'], '추정 (Ø51 관 1 mm)', 'est')
    a('배터리 VEGA 6S 5200 (135×52×43)', p['bat_g'], *pk['battery'][::2], 'parts.json 판매처 값 (확인 필요, 740 g 도 따로 셈)', 'spec', '배터리')
    PJ = 'parts/parts.json'; a('비행 컨트롤러 Pixhawk 6C Mini A', 42.4, *pk['pixhawk'][::2], PJ, 'spec'); a('비행 컨트롤러 방진 받침', 15, *pk['pixhawk'][::2], '추정', 'est'); a('나눔판 PDB-HEX', 12, *pk['pdb'][::2], PJ, 'spec'); a('콘덴서 390 µF 63 V', 10, *pk['cap'][::2], '추정', 'est'); a('서보 전원 BEC12S-PRO', 5, *pk['bec'][::2], PJ, 'spec'); a('예비 BEC12S-PRO', 5, *pk['bec2'][::2], PJ, 'spec'); a('BEC 합침 다이오드 (쇼트키 2개)·7.5 A 퓨즈', 6, *pk['diode'][::2], '추정', 'est'); a('수신기 RP3 V2 + 안테나', 4.6, *pk['receiver'][::2], PJ, 'spec'); a('GPS·나침반 GEP-M10-DQ (22×22×8.2)', p.get('gps_g', 8.), *pk['gps'][::2], PJ, 'spec'); a('GPS 덮개·받침 (꼬리관 위)', 8, pk['gps'][0], pk['gps'][2], '추정', 'est'); a('부저', 3, *pk['buzzer'][::2], '추정', 'est'); a('앞 ESC Skywalker 60A V2', 68, *pk['esc'][::2], PJ, 'spec')
    for s, x in (('앞', xf), ('뒤', xr)):
        o(f'리프트 모터 MN501-S KV360 ×2 ({s}', x, 78, k='spec', grp='모터'); o(f'리프트 프롭 P18×6.1 ×2 ({s}', x, 102, k='est', grp='모터'); o(f'리프트 모터 받침 (붐 클램프, 구입) ×2 ({s}', x, 54, grp='모터')
    o('리프트 ESC 6S 40 A ×2 (앞', p['esc_x'][0], 22); o('리프트 ESC 6S 40 A ×2 (뒤', p['esc_x'][1], 22)
    x0, x1 = xf-30, xr+30; a('붐 카본관 Ø25/23 ×2', 2*tube(25, 23, x1-x0-90), (x0+x1)/2, bz, '계산 (관절 자리 90 mm 뺌)', 'calc')
    o('접이 관절 ×2', p['joint'][0], bz, k='spec') if 0 else [a(f'접이 관절 ×2 ({s})', 164, x, bz, '옛 표: 판매 글 82 g', 'spec') for s, x in zip('앞뒤', p['joint'])]
    a('출력 붐 허브 ×2 (치수로 셈)', legs.HUB['total_g'], 222, bz+10, '계산: '+legs.HUB['how'], 'calc')
    o('날개 안쪽 스파 Ø20/18', sx, sz, n='날개 안쪽 스파 Ø20/18 × 900 mm', f=900/810); a('날개 안쪽 스파 속 보강관 Ø18/14 × 600 mm', tube(18, 14, 600), sx, sz, '계산', 'calc'); o('날개 안쪽 스파 속 심관 Ø14/10', sx, sz, n='날개 안쪽 스파 속 심관 Ø14/8 × 320 mm', f=tube(14, 8, 320)/old('날개 안쪽 스파 속 심관 Ø14/10')['m']); a('스파 겹관 접착', 8, sx, sz, '옛 표: 추정', 'est')
    Lo = np.hypot(ou['b'][0]-ou['a'][0], ou['b'][1]-ou['a'][1]); a(f"날개 바깥 스파 Ø{ou['D']:.0f}/{ou['d']:.0f} × {Lo:.0f} mm ×2", 2*tube(ou['D'], ou['d'], Lo), (ou['a'][0]+ou['b'][0])/2, 73, '계산', 'calc'); a('스파 겹침 받침 ×4 (길이 30)', 44, 222, 74, '추정', 'est')
    a('뿌리 뒤 핀 Ø14/10 × 202 mm ×2', 2*tube(pn['D'], pn['d'], 202), pn['x'], pn['z'], '계산', 'calc'); a('리브 접착 턱·핀 바깥 받침', 20, pn['x'], pn['z'], '추정', 'est')
    xm = T['xr']+(T['xt']-T['xr'])*.45; fa = T['b']*(T['cr']+T['ct'])/2/(340*140); fb = T['b']/340; h = T['b']*np.sin(g)      # 판 무게 = 옛 판 x 넓이비, 봉 = 길이비
    o('출력 V 꼬리 가운데', T['xr']+40, T['z']); o('출력 V 꼬리 고정판', xm+53, T['z']+.45*h, f=fa); o('출력 러더베이터', xm+119, T['z']+.48*h, f=fa); o('힌지 봉', xm+101, T['z']+.48*h, f=fb); o('꼬리 서보 KST', xm+77, T['z']+50); o('V 판 카본관', xm+56, T['z']+80, f=fb)
    a('V 판 작은 봉·나사·플러그', 7.2, T['xr']+40, T['z'], '옛 표', 'est'); L = tb['x1']-tb['x0']; a(f"꼬리관 Ø{tb['D']:.0f}/{tb['d']:.0f} × {L:.0f} mm", tube(tb['D'], tb['d'], L), tb['x0']+L/2, (tb['z0']+T['z'])/2, '계산', 'calc'); a('꼬리관 뿌리 속관 Ø26/24 × 230 mm (x 230~460)', tube(26, 24, 230), 345, 73, '계산', 'calc')
    o('에일러론 서보', 296, 72); o('피토', 170, 70)
    for i, s in enumerate(('앞', '뒤')):
        R_, F_ = np.array(gl['root'][i]), np.array(gl['foot'][i]); L_ = np.linalg.norm(F_-R_); u_ = (F_-R_)/L_; c_ = R_+u_*(L_-gl['clamp'])/2; a(f"다리 유리섬유 판 {gl['b']:g}×{gl['t']:g} × {L_+gl['clamp']:.0f} mm ×2 ({s})", 2*gl['b']*gl['t']*(L_+gl['clamp'])*1.95e-3, c_[0], c_[2], '계산 (밀도 1.95)', 'calc', '다리'); a(f"다리 유리 끈통 ±45도 {gl['sleeve']} mm ×2 ({s})", 2*2*(gl['b']+gl['t']+2*gl['sleeve'])*gl['sleeve']*1.8e-3*(L_+gl['clamp']), c_[0], c_[2], '계산 (밀도 1.8)', 'calc', '다리'); a(f'다리 신발 TPU + 나일론 나사 ×2 ({s})', 2*gl['shoe_g'], F_[0], F_[2], '추정', 'est', '다리')
    wm = wire_mass(p); V = '계산: 길이 x g/m (실리콘 전선 무게는 어림)'; a('몸통 속 전선', *wm['몸통'], 72, V, 'calc'); a('붐 속·날개 속 전원선 (모터선 포함)', *wm['붐'], bz, V, 'calc'); a('꼬리 서보 선', *wm['꼬리'], 63, V, 'calc')
    a('뿌리 플러그 XT60H ×2쌍', 15.4, 178, 68, PJ, 'spec'); a('뿌리 신호 플러그 6핀 ×2쌍', 12, 150, 68, '추정', 'est'); a('AS150U 한 쌍·납·수축관', 28, 158, 82, '추정: 한 쌍 17 g (한 판매처) + 납·수축관', 'est'); a('붐 속 모터 총알 플러그·수축관', 20, (xf+xr)/2, bz, '추정', 'est')
    a('나사·인서트·벨크로', 71, 215, 62, '옛 표: 추정', 'est'); a('접착제', 32, 290, 62, '옛 표: 추정', 'est')
    if p['ballast']: a('붐 앞 끝 무게추 ×2', p['ballast'], p['ballast_x'] or xf-18, bz, '고른 값', 'calc')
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
    q = p['gleg']; D['다리 발 ↔ 앞 프롭 (앞뒤)'] = min(q['root'][0][0], q['foot'][0][0])-q['b']/2-p['nose_prop']-12; D['접은 붐 (아래 z 35) ↔ 다리 뿌리 (위아래)'] = 35-q['root'][1][2]-12; D['뒤 다리 (펴진 채) ↔ 뒤 리프트 원판 (위아래)'] = pz-15-q['root'][1][2]-10
    D['앞뒤 원판 사이'] = p['xr']-p['xf']-2*r; D['좌우 원판 사이'] = 2*(by-r); return {k: round(float(v), 1) for k, v in D.items()}
# ---- 하중 ----
Zt = lambda D, d=0: np.pi/32*(D**4-d**4)/D; It = lambda D, d=0: np.pi/64*(D**4-d**4)
def points(p, I):      # 무게점 [kg, x, y, z (m)] 과 묶음 이름
    pt, tg = [], []; add = lambda m, x, y, z, t: (pt.append([m/1e3, x/1e3, y/1e3, z/1e3]), tg.append(t)); by = p['boom_y']; ys = np.arange(120, 1000, 20.); cw = np.array([G.at(y)[1] for y in ys]); cw = cw/cw.sum(); xw = np.array([G.at(y)[0]+.42*G.at(y)[1] for y in ys]); g = np.radians(p['tail']['G']); T = p['tail']
    for q in I:
        n, m, x, z = q['n'], q['m'], q['x'], q['z']
        if n.startswith('출력 날개 ×2'): dx = x-(cw*xw).sum(); [add(m/2*c, a+dx, s*y, z, 'wing') for y, c, a in zip(ys, cw, xw) for s in (1, -1)]
        elif '한 줄 더' in n or '껍질 1.2' in n: [add(m/20, x, s*y, z, 'wing') for y in np.linspace(120, 402, 10) for s in (1, -1)]
        elif '다리 유리' in n or '다리 신발' in n:
            i = 0 if '앞' in n else 1; R_, F_ = np.array(p['gleg']['root'][i]), np.array(p['gleg']['foot'][i])
            if '신발' not in n: [add(m*.75/10, *((R_+(F_-R_)*u)*[1, s, 1]), 'leg') for u in np.linspace(0, .8, 5) for s in (1, -1)]      # 나머지 25 % 와 신발은 발 질량으로 따로 풂
        elif '바깥 스파' in n: a, b = p['outer']['a'], p['outer']['b']; [add(m/20, a[0]+(b[0]-a[0])*u, s*(a[1]+(b[1]-a[1])*u), z, 'wing') for u in np.linspace(.05, .95, 10) for s in (1, -1)]
        elif n.startswith('에일러론 서보'): [add(m/2, x, s*(620 if '선' not in n[8:] else 360), z, 'wing') for s in (1, -1)]
        elif '뒤 핀' in n: [add(m/2, x, s*150, z, 'wing') for s in (1, -1)]
        elif '겹침 받침' in n: [add(m/2, x, s*376, z, 'wing') for s in (1, -1)]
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
    fq = lambda I, L, m: float(np.sqrt(3*E_C*I*1e-12/L**3/m)/2/np.pi); tl = tg == 'tail'; mt = pt[tl,0].sum(); Lt = (pt[tl,0]*x[tl]).sum()/mt-.316; Ib = It(25, 23); core = (tg == 'core') | tl | (tg == 'leg'); mc = pt[core,0].sum(); mo = pt[~core,0].sum(); ks = 48*E_C*It(20, 10)*1e-12/(2*by)**3; fs = float(np.sqrt(ks*(mc+mo)/(mc*mo))/2/np.pi)
    b = (tg == 'boom') & (y > 0); w = (tg == 'wing') & (y > 0); no = np.zeros(4, bool); ff = (F[:,1] > 0) & (F[:,0] < .2); fr = (F[:,1] > 0) & (F[:,0] > .2); fa = F[:,1] > 0; hx = (.137, .307); j = [q/1e3 for q in p['joint']]
    C = {'꼬리관 뿌리': dict(sel=tl, foot=no, at=np.array([.323, 0, .073]), fr=fq(It(tb['D'], tb['d']), Lt, mt)), '꼬리관 x 460 (속관 끝)': dict(sel=tl & (x > .46), foot=no, at=np.array([.46, 0, .067]), fr=fq(It(tb['D'], tb['d']), Lt, mt)), '붐 앞 허브 끝': dict(sel=b & (x < hx[0]), foot=ff, at=np.array([hx[0], by, zb]), fr=fq(Ib, hx[0]-p['xf']/1e3, .25)), '붐 뒤 허브 끝': dict(sel=b & (x > hx[1]), foot=fr, at=np.array([hx[1], by, zb]), fr=fq(Ib, p['xr']/1e3-hx[1], .25)),
        '접이 관절 앞': dict(sel=b & (x < j[0]-.001), foot=no, at=np.array([j[0], by, zb]), fr=fq(Ib, hx[0]-p['xf']/1e3, .25)), '접이 관절 뒤': dict(sel=b & (x > j[1]+.001), foot=no, at=np.array([j[1], by, zb]), fr=fq(Ib, p['xr']/1e3-hx[1], .25)),
        '앞 스파 y 300 (속 보강관 끝)': dict(sel=(b | w) & (y > .30), foot=fa, at=np.array([sx, .30, zs]), fr=fs), '날개 뿌리 y 110': dict(sel=(b | w) & (y > .11), foot=fa, at=np.array([sx, .11, zs]), fr=fs), '앞 스파 y 25': dict(sel=(b | w) & (y > .11), foot=fa, at=np.array([sx, .0245, zs]), fr=fs), '앞 스파 y 160 (심관 끝)': dict(sel=(b | w) & (y > .16), foot=fa, at=np.array([sx, .16, zs]), fr=fs), '앞 스파 y 371': dict(sel=(b | w) & (y > .371), foot=fa, at=np.array([sx, .371, zs]), fr=fs),
        '바깥 스파 y 571': dict(sel=w & (y > .571), foot=no, at=np.array([.255, .571, zs]), fr=fq(It(p['outer']['D'], p['outer']['d']), .25, max(.05, pt[w & (y > .451),0].sum()))),
        '바깥 스파 y 451': dict(sel=w & (y > .451), foot=no, at=np.array([.239, .451, zs]), fr=fq(It(p['outer']['D'], p['outer']['d']), .25, max(.05, pt[w & (y > .451),0].sum()))), '옆판 (앞쪽 짐)': dict(sel=(tg == 'core') & (x < sx-.001), foot=no, at=np.array([sx, 0, zs]), fr=fs),
        'V 판 뿌리': dict(sel=tl & (y > .05), foot=no, at=np.array([.93, .017, .065]), fr=fq(It(10, 8), .13, .16))}
    F[:,1] *= side      # y 를 뒤집어 고른 것을 되돌림
    for c in C.values(): c['at'] = c['at']*[1, side, 1]
    return F, C
def flight(pt, F, Fo):      # 힘을 받은 단단한 몸이 받는 가속도로 바로 셈
    M, c, r, I = land.body(pt); f = F-c; al = np.linalg.solve(I, np.cross(f, Fo).sum(0)); a = Fo.sum(0)/M; z = np.zeros(3); g = np.array([0, 0, -land.g0]); return dict(H=[(0., a+g, al, z, Fo, np.zeros(4), g)], M=M, c=c)
def parts_load(M, p, thr=None):
    """자리별 모멘트 -> 카본 응력 (MPa)·안전율"""
    h = lambda n, ax: float(np.sqrt((M[n][:,ax]**2).sum(1)).max()); T = float(np.abs(M['날개 뿌리 y 110'][:,1]).max()); tb, ou, pn = p['tube'], p['outer'], p['pin']; arm = (pn['x']-p['spar'][0])/1e3; Fp = T/arm; R = {}
    def add(n, Nm, Z): s = Nm*1e3/Z; R[n] = dict(Nm=round(Nm, 1), MPa=round(s), sf=round(SIG/max(s, 1e-6), 1))
    add('꼬리관 뿌리 (속관 있음)', h('꼬리관 뿌리', [1, 2]), Zt(tb['D'], tb['d']-2)); add('꼬리관 x 460 (속관 끝)', h('꼬리관 x 460 (속관 끝)', [1, 2]), Zt(tb['D'], tb['d'])); add('붐 앞 허브 끝', h('붐 앞 허브 끝', [1, 2]), Zt(25, 23)); add('붐 뒤 허브 끝', h('붐 뒤 허브 끝', [1, 2]), Zt(25, 23)); add('앞 스파 가운데 (겹관)', h('앞 스파 y 25', [0, 2]), Zt(20, 8)); add('앞 스파 y 160 (심관 끝)', h('앞 스파 y 160 (심관 끝)', [0, 2]), Zt(20, 14)); add('앞 스파 y 300 (속 보강관 끝)', h('앞 스파 y 300 (속 보강관 끝)', [0, 2]), Zt(20, 18)); add('앞 스파 y 371 (바깥 스파 몫 뺌)', float(np.hypot(*(M['앞 스파 y 371']-M['바깥 스파 y 451']*(63/136))[:,[0, 2]].T).max()), Zt(20, 18)); add('바깥 스파 y 451', h('바깥 스파 y 451', [0, 2]), Zt(ou['D'], ou['d']))
    add('뿌리 뒤 핀', Fp*.0185, Zt(pn['D'], pn['d'])); add('V 판 뿌리 관 Ø10/8', h('V 판 뿌리', [0, 2]), Zt(10, 8)); hp = plate_h(207, p['plate']['y'])[1]-plate_h(207, p['plate']['y'])[0]; None
    le, c, tc = G.at(200); a, b = G.foil(200, tc); Am = np.trapezoid(a-b, G.U)*c*c*.92; J = max(h('접이 관절 앞', [1, 2]), h('접이 관절 뒤', [1, 2]))
    R['뿌리 비틀림'] = dict(Nm=round(T, 1), 핀_짝힘_N=round(Fp), 날개껍질_MPa=round(T*1e3/(2*Am*ROOT_W), 1)); R['접이 관절'] = dict(Nm=round(J, 1), sf_시험하중_27Nm=round(27/max(J, 1e-6), 1)); return R
def loads(p, I):
    pt, tg = points(p, I); C = cutset(p, pt, tg, 1)[1]; O, by, DJ, RB, lim, check = legs.run(p, pt, tg, cutset, parts_load)
    # 비행
    n = 3.8; ys = np.arange(5, 1000, 10.); cc = np.array([G.at(y)[1] for y in ys]); el = np.sqrt(1-(ys/1000)**2); d = cc/cc.sum()+el/el.sum(); d /= d.sum(); W = pt[:,0].sum()*land.g0; q4 = np.array([G.at(y)[0]+.25*G.at(y)[1] for y in ys]); xc = (pt[:,0]*pt[:,1]).sum()/pt[:,0].sum()*1e3; xl = (d*q4).sum(); xt = 930.; Lt = n*W*(xc-xl)/(xt-xl); Lw = n*W-Lt
    P3 = np.array([(a, s*y, 70) for y, a in zip(ys, q4) for s in (1, -1)]+[(xt, s*150, 160) for s in (1, -1)])/1e3; Fz = np.array([Lw*k/2 for k in d for s in (1, -1)]+[Lt/2]*2); f3 = np.c_[0*Fz, 0*Fz, Fz]
    def fl(nm, Pp, Ff):
        o = flight(pt, Pp, Ff); D = {}
        for k, c in C.items(): c = dict(c); a = c['at']; y = Pp[:,1]; x = Pp[:,0]; c['foot'] = {'꼬': x > .6 if '당김' in nm else np.zeros(len(y), bool), 'V': (x > .6) & (y > 0) if '당김' in nm else np.zeros(len(y), bool)}.get(k[0], (y > a[1]) & (x < .7) if ('스파' in k or '뿌리 y' in k) else (y > .3) & (np.abs(Pp[:,2]-.09) < .005) & ((x < a[0]) if '앞' in k else (x > a[0])) if ('붐' in k or '관절' in k) else np.zeros(len(y), bool)); c['fr'] = None; D[k] = c
        O[nm] = parts_load({k: v['Md'] for k, v in land.cuts(o, pt, Pp, D).items()}, p)
        c = dict(sel=((tg == 'core') | (tg == 'leg')) & (pt[:,1] < .172), foot=np.zeros(len(Pp), bool), at=np.array([.172, 0, .0735]), fr=None); m = float(np.abs(land.cuts(o, pt, Pp, dict(a=c))['a']['M'][:,1]).max()); s_ = 1.8*m*1e3/(2*4*26**2/6); O[nm]['카본 옆판 창·홈 자리 x 172 (덧판, 모서리 R5, 집중 1.8배)'] = dict(Nm=round(m, 1), MPa=round(s_), sf=round(SIG/s_, 1))
    fl('날개 당김 3.8 g (펼친 양력)', P3, f3); mot = np.array([(x, s*p['boom_y'], 90) for x in (p['xf'], p['xr']) for s in (1, -1)])/1e3; T1 = 4.644*land.g0
    fl('앞 모터 100 %, 뒤 0', mot, np.array([[0, 0, T1]]*2+[[0, 0, 0]]*2)); fl('네 모터 80 %', mot, np.array([[0, 0, 1.86*7.0285*land.g0/4]]*4))
    g = np.radians(p['tail']['G']); S1 = p['tail']['b']*(p['tail']['cr']+p['tail']['ct'])/2e6; Fv = .5*1.225*(100/3.6)**2*S1*.8; Lb = p['tail']['b']*.45/1e3; m1 = 2*Fv*np.cos(g)*.61; tb = p['tube']
    O['꼬리 양력 100 km/h, CL 0.8'] = {'꼬리관 뿌리': dict(Nm=round(m1, 1), MPa=round(m1*1e3/Zt(tb['D'], tb['d'])), sf=round(SIG*Zt(tb['D'], tb['d'])/m1/1e3, 1)), 'V 판 뿌리 관 Ø10/8': dict(Nm=round(Fv*Lb, 1), MPa=round(Fv*Lb*1e3/Zt(10, 8)), sf=round(SIG*Zt(10, 8)/(Fv*Lb)/1e3, 1))}
    DD = {k: round(float(v), 1) for k, v in DJ.items()}; J = joints.checks(p, DD, ROOT_W, ROOT_W2, by); return dict(cases=O, joint_loads=DD, joints=J, by_tilt=by, rebound=RB, slide_limit=lim, hub=legs.HUB, check=check, freq_Hz={k: round(v['fr'], 1) for k, v in C.items()}, side_kg=dict(core=round(float(pt[(tg == 'core') | (tg == 'tail'),0].sum()), 2), booms=round(float(pt[tg == 'boom',0].sum()), 2), wings=round(float(pt[tg == 'wing',0].sum()), 2)))
def summary(L):      # 자리마다 가장 나쁜 경우 (휨 증폭 넣은 값과 뺀 값 가운데 나쁜 쪽). 참고·비교 경우는 뺌
    R = []; ks = []; [ks.append(k) for v in L['cases'].values() for k in v if k not in ks and k not in ('_worst', '뿌리 비틀림')]
    for k in ks:
        c = [(v[k].get('sf', v[k].get('sf_시험하중_27Nm')), n, v[k]['Nm']) for n, v in L['cases'].items() if k in v and '참고' not in n and '비교' not in n]; b = min(c); R.append(dict(part=k+(' (시험 하중 27 N·m 와 비교)' if k == '접이 관절' else ''), case=b[1], Nm=b[2], sf=b[0]))
    L['summary'] = R; B = {b['case']: b for b in L['by_tilt']}; l = L['slide_limit']; J = [b for b in L['by_tilt'] if b['judged']]; m = lambda k: max(b[k] for b in J)
    L['slide_note'] = f"모터를 끈 채 3도까지 기울고 마찰 0.2~0.4 일 때, 앞으로 {-0+l['vxneg']*3.6:.1f}, 뒤로 {l['vxpos']*3.6:.1f}, 옆으로 {min(l['vyneg'], l['vypos'])*3.6:.1f} km/h 까지는 1.5 초 동안 아무것도 땅에 닿지 않았습니다 (3 m/s 까지만 봄). 더 빠르면 되튄 뒤 꼬리나 프롭이 닿는 경우가 있습니다."
    L['note'] = f"다리는 유리섬유 판 4장입니다. 7.2 km/h 로 3도까지 기울어 닿으면 땅이 최대 {m('g')} g 로 밀고, 다리가 {m('stroke')} mm 휘며, 앞 프롭은 땅에서 {min(b['prop_slide_mm'] for b in J)} mm 남습니다. 뼈대에서 가장 낮은 안전율은 {min(b['sf'] for b in J)}, 유리섬유 판은 {min(b['glass_sf'] for b in J)} 입니다 (휨 세기 1448 MPa 짜리 판일 때. 1055 MPa 짜리면 {min(b['glass_sf_low'] for b in J)}) (피로와 세기 -10 % 를 넣은 값)."; return L
def save(out): js = json.dumps(out, ensure_ascii=False, indent=1, default=lambda v: v.item()); (G.HERE/'layout.json').write_text(js, encoding='utf8'); (G.HERE/'layout_data.js').write_text('// layout.py 가 만듦. 손으로 고치지 말 것\nwindow.LAYOUT='+js+';\n', encoding='utf8'); return out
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
        calibration=dict(old_wing_g=round(OLD_WING, 1), k_wing=round(K_WING, 3), old_body_g=round(OLD_BODY, 1), body_g_m2=round(BODY_GSM*1e6)), items=I,
        result=dict(mass=round(M), est_pct=round(100*sum(q['m'] for q in I if q['kind'] == 'est')/M), cg=[round(x, 1), round(z, 1)], motor_mid=mid, mid_offset=round(mid-x, 1), hover_front_pct=round(fr*100, 1), hover_front_g=round(M*fr/2), hover_rear_g=round(M*(1-fr)/2), np=round(npd, 1), np_detail={k: round(float(q), 4) for k, q in nt.items()}, sm=round(sm(x), 1), margin=margin, errors10=err, mc_cg=[round(q, 1) for q in mc], mc_sm=[round(sm(q), 1) for q in mc[::-1]], mc_mass=[round(q) for q in mcm], reserve_to_max_g=round(p['wmax']-M),
            wing_loading_g_dm2=round(M/(S/1e4), 1), stall_kmh=round(v*3.6, 1), cruise_kmh=round(vc*3.6, 1), trim=TR), aileron=aileron(p, (x, z)), battery_cases=bat_cases(p), currents=perf.currents(M), wires=wire_mass(p), packing=PK, packing_info=pk, discs=discs(p), perf=perf.run(p, M, S/1e6), loads=loads(p, I))
    summary(out['loads']); return save(out)
if __name__ == '__main__':
    import sys
    if '--resum' in sys.argv: o = json.load(open(G.HERE/'layout.json', encoding='utf8')); p = json.loads(json.dumps(P)); o['inputs'] = p; o['packing'], o['packing_info'] = packing(p); o['discs'] = discs(p); o['perf'] = perf.run(p, o['result']['mass'], G.ref()[0]/1e6); o['currents'] = perf.currents(o['result']['mass']); summary(o['loads']); save(o)
    else: main()
