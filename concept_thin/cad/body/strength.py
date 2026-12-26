"""몸통 출력물 손 검산 -> out/strength.json. python strength.py
세기는 가정 (시험 아님, concept_thin/joints.py 와 같음): PLA 20 MPa, 층 사이 전단 11.4, 에폭시-PLA 1.25 (5 에 반만 붙고 가장자리 2배). 합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 1.8 / 접착 2.0"""
from body_lib import *; import datetime
P = json.load(open(HERE/'params.json', encoding='utf8')); N, B = P['nose'], P['body']; PLA, SH, EP = 20., 11.4, 1.25; R = []; m_ = lambda s: sum(i['m'] for i in LAY['items'] if s in i['n'])
def a(part, what, val, lim, need, note=''): R.append(dict(part=part, check=what, load=round(float(val), 2), limit=lim, sf=round(lim/val, 2), need=need, ok=bool(lim/val >= need), note=note))
H = 118.; bc = N['motor']['bolt_circle']; M = H*(108+N['motor_x']); r = bc/2/np.sqrt(2); f = M/(4*r); t = N['plate_t']      # 프롭 (x -108) 을 옆이나 위로 118 N
a('B4', f'모터 판 {t} mm 휨: 나사 하나 {f:.0f} N, 옆 살까지 4.7 mm, 폭 12 만 셈', 6*f*4.7/(12*t*t), PLA, 1.8, '프롭 자리를 손으로 118 N')
a('B4', '판과 옆볼 사이, 층 사이로 당겨짐: 레일 4개 (9.5×9.4), 위아래 간격 20', M/20/2/(9.5*9.4), SH, 1.7, '같은 하중'); a('B4', '모터 나사 머리 밑 눌림 (M3, 5.5-3.4)', f/(np.pi/4*(5.5**2-3.4**2)), PLA*2, 1.8, '눌림 40 MPa 가정')
W = m_('배터리 VEGA')*1e-3*9.81; Y = IF['keel']['y']-IF['keel']['t']/2
LC = LAY['loads']['landing']['cases']; G1, G2 = LC[0]['g'], LC[1]['g']
for g, nm in ((G1, f'착지 3.6 km/h {G1} g'), (G2, f'참고: 착지 7.2 km/h {G2} g')):
    F_ = W*g; need = 1.5 if g == G1 else 0.; a('B5', '바닥판 2 mm 휨 (배터리가 고르게 누른다고 봄, 창 두 개 뺀 폭 68)', F_*2*Y/8/(68*4/6), PLA, need, nm); a('B5', '너트 구멍 눌림 M3 6개, 두께 3.45', F_/6/(3*3.45), PLA, 1.8 if g == G1 else 0., nm)
a('B5', '멈춤턱 2.5 mm 휨 (배터리 앞뒤 3 g, 턱 두 개 11 mm, 높이 7)', 6*W*3/2*4.5/(11*2.5**2), PLA, 1.7, '3 g 가정. 끈은 안 셈')
Mb = H*(150+108); a('B1-B2', '이음 혀 접착: 배와 옆 둘레 240, 폭 12, 앞을 118 N 으로 듦, 높이 45', Mb/45/(240*12/2), EP, 2., '옆판이 없다고 본 값 (실제로는 옆판이 대부분 받음)')
q = .5*1.225*(100/3.6)**2; cp = 1.; w = q*cp*1e-6
def beam(b, n, h, L): A1, A2 = b*1., n*h; c = (A1*.5+A2*(1+h/2))/(A1+A2); I = b/12+A1*(c-.5)**2+n*h**3/12+A2*(1+h/2-c)**2; Mm = w*b*L*L/8; return Mm*(1+h-c)/I, 5*w*b*L**4/384/2700/I
s, d = beam(66., 2, 5., 170.); a('HB', f'100 km/h 에서 빨려 올라감 (Cp -{cp} 가정), 앞 나사와 뒤 혀로만 잡힘. 가운데 {d:.1f} mm 뜸', s, PLA, 1.5, '굽은 모양의 도움은 안 셈'); s, d = beam(35., 1, 3., 170.); a('CF', f'같음, 골 하나 폭 35. 가운데 {d:.1f} mm', s, PLA, 1.5, '옆 나사 도움은 안 셈')
n = 8; A = .185*.2; a('CF', '나사 머리 밑 1.5 mm 뜯김 (나사 8개, 하나에 두 배 몰림)', 2*q*A/n/(np.pi*6.6*1.5), SH, 1.8, f'덮개 전체 {q*A:.0f} N'); a('HB', '나사 하나가 반을 받음: 머리 밑 뜯김', q*.066*.17/2/(np.pi*6.6*1.5), SH, 1.8)
a('B0', '나사 4개 머리 밑 1.6 mm 뜯김, 덮개를 앞으로 50 N 당김 (구멍 눌림)', 50/4/(3*1.6), PLA, 1.8, '손힘 가정'); a('B3', '나사 2개 구멍 눌림, 뒤로 50 N 당김 (벽 2.1)', 50/2/(3*2.1), PLA, 1.8, '손힘 가정')
a('E7', '플러그 받침 판 2.4 mm 휨: 꽂는 힘 60 N 을 세모 살 두 줄 (3×9), 팔 15', 6*60*15/(2*3*9.**2), PLA, 1.7, '60 N 가정')
import legparts as LG
Lg = P['legs']; FT, TU, E, Q_ = Lg['foot'], Lg['tube'], Lg['elbow'], Lg['load']; HN = Q_['foot_h']; nm = '착지 3.6 km/h (제안 값)'; bar, leg = Lg['hoop']['bar'][0], Lg['hoop']['leg'][0]
def zmin(m, o, ax):      # m 을 점 o 에서 ax 에 수직으로 자른 면의 가장 작은 단면 계수 (서로 수직인 두 방향, z 위가 첫째)
    ax = np.array(ax)/np.linalg.norm(ax); e = np.cross([0, 0, 1.], ax); R_ = np.array([e, [0, 0, 1.], ax]); R_ = R_ if np.linalg.det(R_) > 0 else np.array([-e, [0, 0, 1.], ax]); c = m.transform(np.c_[R_, -R_@np.array(o)]).slice(0.); A = Sx = Sy = Ix = Iy = 0.
    for p in c.to_polygons(): x, y = p.T; X, Y = np.roll(x, -1), np.roll(y, -1); k = x*Y-X*y; A += k.sum()/2; Sx += ((x+X)*k).sum()/6; Sy += ((y+Y)*k).sum()/6; Ix += ((x*x+x*X+X*X)*k).sum()/12; Iy += ((y*y+y*Y+Y*Y)*k).sum()/12
    cx, cy = Sx/A, Sy/A; b = c.bounds(); return min((Ix-A*cx*cx)/max(b[2]-cx, cx-b[0]), (Iy-A*cy*cy)/max(b[3]-cy, cy-b[1]))
a('B7', f"안장: 볼트에서 관까지 휨. 볼트 줄마다 속 찬 판 8×21 만 셈, 볼트 {Q_['screw']} N, 팔 24", Q_['screw']*24/(8*21**2/6), PLA, 1.7, nm); a('B8', '너트 밑 살 2.6 mm 뜯김 (가장 얇은 x 272)', Q_['screw']/(np.pi*7*2.6), SH, 1.7, nm)
for i, c in enumerate('FR'):
    M_, u = LG.frame(i); m = load(f'B9{c}').transform(np.linalg.inv(np.vstack([M_, [0, 0, 0, 1]]))[:3]); a('B9'+c, f"꺾쇠 다리 물림 뿌리 (s {TU['leg_s0']+1:.0f}) 휨 {Q_['elbow']} N.m", Q_['elbow']*1e3/zmin(m, u*(TU['leg_s0']+1), u), PLA, 1.7, nm+', CAD 단면')
g_ = E['socket_s']-TU['leg_s0']; a('B9', f"다리관이 물림 {g_:.0f} mm 벽을 누름 {Q_['leg']} N.m", 6*Q_['leg']*1e3/(leg*g_**2), PLA, 1.8, nm); gl = E['sleeve_y1']-E['sleeve_y0']; a('B9', f"가로관 접착 {gl:.0f} mm 비틀림 {Q_['bar_t']} N.m", 2*Q_['bar_t']*1e3/(np.pi*bar**2*gl), EP, 2., nm)
Zp = np.pi/32*(8**4-6**4)/8; hc = TU['rod_h']-FT['cap_h']; sb = hc-Lg['hoop']['crush']-FT['glide_h']; su = FT['post_L']+FT['cap_h']; a('B10', f'가운데 카본 핀 Ø8/6 휨: 옆힘 {HN} N, 팔 {hc:.1f}', HN*hc/Zp, 200., 2., nm); a('B10', f'핀 밑 물림 {sb:.0f} mm 눌림', 6*HN*(FT['glide_h']+sb/2)/(8*sb**2), PLA, 1.8, nm); a('B10', f'핀 위 물림 {su:.0f} mm 눌림', 6*HN*(hc+su/2)/(8*su**2), PLA, 1.8, nm); a('B10', '기둥이 봉 안을 누름 15 mm', 6*HN*(TU['rod_h']+7.5)/(FT['post_D']*FT['post_L']**2), PLA, 1.8, nm)
Ls = Lg['stop']['L']; sn = '눌린 다리를 갑자기 놓을 때 약 800 N (최종 검사의 추정)'; a('멈춤 고리', f'봉에 붙은 접착 {Ls:g} mm, 800 N', 800/(np.pi*16*Ls), EP, 2., sn); a('B11', '참고: 마개 접착 12 mm 혼자 800 N 을 받을 때', 800/(np.pi*leg*12), EP, 0., sn+'. 부싱도 붙이면 나눠 받음'); a('B11', '참고: 마개 턱 2 mm 뜯김, 800 N', 800/(np.pi*18*Lg['cap']['lip']), SH, 0., sn); a('B11', f"마개 턱 2 mm 뜯김, {Q_['stop']} N", Q_['stop']/(np.pi*18*Lg['cap']['lip']), SH, 1.8, '같음'); a('B11', '마개 접착 12 mm', 2*Q_['stop']/(np.pi*leg*12), EP, 2., '같음')
K_ = P['pin']; sl = load('B8R').transform(np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, -K_['x']]])).slice(-3.6); tp = max(p[:, 1].max() for p in sl.to_polygons()); K_['top'] = float(min(K_['top'], tp)); y0, y1 = K_['y']; ym = (y0+y1)/2; n_ = '뿌리 핀 418 N 위아래, 날개 비틀림 33 N.m (배치 담당 2026-12-27)'; T_ = K_['N']*(ym-32.6)/11; bl = y1-y0; r_ = K_['top']-K_['z']-K_['bore']/2; h_ = K_['seat']-K_['z']-K_['bore']/2; W_ = ((bl-6.8)*r_**2+6.8*h_**2)/6
a('B8R', f'핀 구멍 눌림 (길이 {bl:.1f}, 가운데 y {ym:.1f})', K_['N']/(14*bl), PLA, 1.8, n_); a('B8R', f'핀 위 지붕 {r_:.1f} mm 휨 (나사 자리 {h_:.1f}), 폭 {K_["bore"]} 단순 보, 고르게 눌림', K_['N']*K_['bore']/8/W_, PLA, 1.8, n_+'. 양끝이 옆살에 이어진 도움은 안 셈'); a('B8R', '핀 옆살 두 줄 당김', K_['N']/(2*bl*(K_['hw']-K_['bore']/2)), PLA, 1.8, n_)
a('B8R', f'옆판 M3 나사 두 개만 셈: 당김 합 {T_:.0f} N (팔 11 mm), 머리·너트 밑 눌림', T_/2/(np.pi/4*(5.5**2-3.4**2)), PLA*2, 1.8, n_+'. 눌림 40 MPa 가정'); a('B8R', '같은 나사, 전단 (구멍 눌림, 물린 길이 8.8)', K_['N']/2/(3*8.8), PLA, 1.8, n_); a('B8R', f'잠금 나사 구멍 눌림, 날개를 {K_["pull_N"]} N 으로 뺌', K_['pull_N']/(3*h_), PLA, 1.8, 'C 담당 값')
OUT.mkdir(exist_ok=True); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R), open(OUT/'strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for k in R: print('  ' if k['ok'] else '!!', k['part'], '|', k['check'], '|', k['load'], '/', k['limit'], '| SF', k['sf'], '>=', k['need'])
