"""몸통 출력물 손 검산 -> out/strength.json. python ../runjob.py 13 strength.py
살 두께는 walls.py 가 진짜 부품에서 잰 값. 계산에 쓴 값이 잰 값보다 유리하거나, 줄 하나라도 합격선 아래거나, stl/ 이 옛것이면 실패 (종료 코드 1)
세기는 가정 (시험 아님, concept_thin/joints.py 와 같음): PLA 20 MPa, 층 사이 전단 11.4, 에폭시-PLA 1.25 (5 에 반만 붙고 가장자리 2배). 합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 1.8 / 접착 2.0"""
from body_lib import *; import datetime, walls; V = walls.measure(); USED = []
def used(k, val=None):      # k = 잰 자리. val = 계산에 쓰려는 값 (없으면 잰 값을 불리한 쪽으로 반올림해서 씀)
    q = V[k]; val = (np.ceil(q['v']*100-1e-6) if q['far'] else np.floor(q['v']*100+1e-6))/100 if val is None else val; USED.append(dict(wall=k, used=round(float(val), 3), measured=q['v'], ok=bool(val >= q['v']-.02 if q['far'] else val <= q['v']+.02))); return float(val)
P = json.load(open(HERE/'params.json', encoding='utf8')); N, B = P['nose'], P['body']; PLA, SH, EP = 20., 11.4, 1.25; R = []; m_ = lambda s: sum(i['m'] for i in LAY['items'] if s in i['n'])
def a(part, what, val, lim, need, note=''): R.append(dict(part=part, check=what, load=round(float(val), 2), limit=lim, sf=round(lim/val, 2), need=need, ok=bool(lim/val >= need), note=note))
H = 118.; bc = N['motor']['bolt_circle']; M = H*(108+N['motor_x']); r = bc/2/np.sqrt(2); f = M/(4*r); t = N['plate_t']      # 프롭 (x -108) 을 옆이나 위로 118 N
e = used('B4.팔'); t = used('B4.판', t); a('B4', f'모터 판 {t} mm 휨: 나사 하나 {f:.0f} N, 옆 살까지 {e:.1f} mm, 폭 12 만 셈', 6*f*e/(12*t*t), PLA, 1.8, '프롭 자리를 손으로 118 N')
a('B4', '판과 옆볼 사이, 층 사이로 당겨짐: 레일 4개, 위아래 간격 20', M/20/2/used('B4.레일 넓이'), SH, 1.7, '같은 하중'); a('B4', '모터 나사 머리 밑 눌림 (M3, 5.5-3.4)', f/(np.pi/4*(5.5**2-3.4**2)), PLA*2, 1.8, '눌림 40 MPa 가정')
W = m_('배터리 VEGA')*1e-3*9.81; Y = IF['keel']['y']-IF['keel']['t']/2
LC = LAY['loads']['landing']['cases']; G1, G2 = LC[0]['g'], LC[1]['g']
for g, nm in ((G1, f'착지 3.6 km/h {G1} g'), (G2, f'참고: 착지 7.2 km/h {G2} g')):
    F_ = W*g; need = 1.5 if g == G1 else 0.; a('B5', '바닥판 2 mm 휨 (배터리가 고르게 누른다고 봄, 창 두 개 뺀 폭 67.5)', F_*2*Y/8/(used('B5.폭')*used('B5.바닥')**2/6), PLA, need, nm); a('B5', f"너트 구멍 눌림 M3 6개, 너트 밑 두께 {used('B5.귀'):.2f}", F_/6/(3*used('B5.귀')), PLA, 1.8 if g == G1 else 0., nm)
a('B5', '멈춤턱 2.5 mm 휨 (배터리 앞뒤 3 g, 턱 두 개 11 mm, 높이 7)', 6*W*3/2*(1+used('B5.턱 높이')/2)/(used('B5.턱 폭')*used('B5.턱')**2), PLA, 1.7, '3 g 가정. 끈은 안 셈')
Mb = H*(150+108); a('B1-B2', '이음 혀 접착: 배와 옆 둘레 233, 폭 12, 앞을 118 N 으로 듦, 높이 45', Mb/45/(used('이음.둘레')*used('이음.길이')/2), EP, 2., '옆판이 없다고 본 값 (실제로는 옆판이 대부분 받음)')
q = .5*1.225*(100/3.6)**2; cp = 1.; w = q*cp*1e-6
def beam(b, n, h, L, v=1.): A1, A2 = b*1., n*h*v; c = (A1*.5+A2*(1+h/2))/(A1+A2); I = b/12+A1*(c-.5)**2+n*v*h**3/12+A2*(1+h/2-c)**2; Mm = w*b*L*L/8; return Mm*(1+h-c)/I, 5*w*b*L**4/384/2700/I
s, d = beam(66.*used('HB.판', 1.), 2, used('HB.살대'), 170., used('HB.살대 폭')); a('HB', f'100 km/h 에서 빨려 올라감 (Cp -{cp} 가정), 앞 나사와 뒤 혀로만 잡힘. 가운데 {d:.1f} mm 뜸', s, PLA, 1.5, '굽은 모양의 도움은 안 셈'); s, d = beam(35.*used('CF.판', 1.), 1, used('CF.살대'), 170.); a('CF', f'참고: 옆 나사가 하나도 없고 살대 하나만으로 170 mm 를 건넌다고 보면 (살대는 가장 낮은 끝 자리). 가운데 {d:.1f} mm', s, PLA, 0., '실제와 다름: 옆 나사가 46 mm 마다 있음. 예전에는 살대를 3 mm 로 가정해 이 줄로 합격시켰음')
L_ = used('CF.폭'); a('CF', f'같음, 옆 나사 줄이 잡고 안쪽 끝은 떠 있음: 폭 {L_:.0f} 이 1 mm 판만으로 버팀 (살대 안 셈), 나사 둘레에 두 배 몰림', 2*w*L_**2/2/(used('CF.판', 1.)**2/6), PLA, 1.5, '두 배 몰림은 가정')
n = 8; A = .185*.2
for k in ('CF', 'CR'): a(k, '나사 머리 밑 뜯김 (나사 8개, 하나에 두 배 몰림)', 2*q*A/n/(np.pi*6.6*used(k+'.머리 밑')), SH, 1.8, f'덮개 전체 {q*A:.0f} N')
for k in ('HB', 'HA'): a(k, '나사 하나가 반을 받음: 머리 밑 뜯김', q*.066*.17/2/(np.pi*6.6*used(k+'.머리 밑')), SH, 1.8)
a('B0', '나사 4개 머리 밑 1.6 mm 뜯김, 덮개를 앞으로 50 N 당김 (구멍 눌림)', 50/4/(3*used('B0.머리 밑')), PLA, 1.8, '손힘 가정'); a('B3', '나사 2개 구멍 눌림, 뒤로 50 N 당김 (벽 2.1)', 50/2/(3*used('B3.머리 밑')), PLA, 1.8, '손힘 가정')
a('E7', '플러그 받침: 위에서 60 N 으로 누름. 다리와 벽에 걸친 판과 살대, 가장 약한 단면', 60*used('E7.팔')/used('E7.단면'), PLA, 1.7, '60 N 가정')
import legparts as LG
Lg = P['legs']; FT, TU, E, Q_ = Lg['foot'], Lg['tube'], Lg['elbow'], Lg['load']; HN = Q_['foot_h']; nm = '착지 3.6 km/h (제안 값)'; bar, leg = Lg['hoop']['bar'][0], Lg['hoop']['leg'][0]
def zmin(m, o, ax):      # m 을 점 o 에서 ax 에 수직으로 자른 면의 가장 작은 단면 계수 (서로 수직인 두 방향, z 위가 첫째)
    ax = np.array(ax)/np.linalg.norm(ax); e = np.cross([0, 0, 1.], ax); R_ = np.array([e, [0, 0, 1.], ax]); R_ = R_ if np.linalg.det(R_) > 0 else np.array([-e, [0, 0, 1.], ax]); c = m.transform(np.c_[R_, -R_@np.array(o)]).slice(0.); A = Sx = Sy = Ix = Iy = 0.
    for p in c.to_polygons(): x, y = p.T; X, Y = np.roll(x, -1), np.roll(y, -1); k = x*Y-X*y; A += k.sum()/2; Sx += ((x+X)*k).sum()/6; Sy += ((y+Y)*k).sum()/6; Ix += ((x*x+x*X+X*X)*k).sum()/12; Iy += ((y*y+y*Y+Y*Y)*k).sum()/12
    cx, cy = Sx/A, Sy/A; b = c.bounds(); return min((Ix-A*cx*cx)/max(b[2]-cx, cx-b[0]), (Iy-A*cy*cy)/max(b[3]-cy, cy-b[1]))
for xb in Lg['bolt']['seat']:
    h, e = used(f'B7.휨 자리 {xb}'), used(f'B7.휨 팔 {xb}'); a('B7', f"안장 x {xb}: 볼트에서 관까지 휨. 볼트 줄마다 속 찬 폭 8 만 셈, 높이 {h:.1f}, 팔 {e:.1f}, 볼트 {Q_['screw']} N", 6*Q_['screw']*e/(8*h*h), PLA, 1.7, nm); a('B7', f'안장 x {xb}: 볼트 머리 위 살 뜯김', Q_['screw']/(np.pi*7*used(f'B7.머리 위 {xb}')), SH, 1.7, nm)
    h = used(f'B8.너트 밑 {xb}'); a('B8', f'블록 x {xb}: 너트 밑 살 {h:.2f} mm 뜯김', Q_['screw']/(np.pi*7*h), SH, 1.8, nm)
for i, c in enumerate('FR'):
    M_, u = LG.frame(i); m = load(f'B9{c}').transform(np.linalg.inv(np.vstack([M_, [0, 0, 0, 1]]))[:3]); a('B9'+c, f"꺾쇠 다리 물림 뿌리 (s {TU['leg_s0']+1:.0f}) 휨 {Q_['elbow']} N.m", Q_['elbow']*1e3/zmin(m, u*(TU['leg_s0']+1), u), PLA, 1.7, nm+', CAD 단면')
g_ = used('B9F.물림', E['socket_s']-TU['leg_s0']); used('B9R.물림', g_); a('B9', f"다리관이 물림 {g_:.0f} mm 벽을 누름 {Q_['leg']} N.m", 6*Q_['leg']*1e3/(leg*g_**2), PLA, 1.8, nm); gl = used('B9F.가로관 접착', E['sleeve_y1']-E['sleeve_y0']); used('B9R.가로관 접착', gl); a('B9', f"가로관 접착 {gl:.0f} mm 비틀림 {Q_['bar_t']} N.m", 2*Q_['bar_t']*1e3/(np.pi*bar**2*gl), EP, 2., nm)
FE = json.load(open(OUT/'elbow_fe.json', encoding='utf8'))
for c in 'FR':
    k = FE.get(f'최종 {c} 1'); cg = load('B9'+c).volume()*RHO; assert k and abs(k['cad_g']-cg) < .06 and k['M_Nm'] == Q_['elbow'], ('elbow_fe.py 를 다시 돌려야 함', c, cg); w = max((v['MPa']/lim, d, n, v['MPa'], lim) for d, r in k['res'].items() for n, lim in (('가장 센 당김', 20.), ('층 사이 당김', 11.4), ('층 사이 미끄럼', 11.4)) for v in [r[n]]); a('B9'+c, f"꺾쇠 3차원 풀이 {Q_['elbow']} N.m ({w[1]}): {w[2]}, 2 mm 평균", w[3], w[4], 1.7, nm+f". 벽: 가로관 둘레 {V[f'B9{c}.가로관 벽']['v']}, 다리관 둘레 {V[f'B9{c}.다리관 벽']['v']} mm")
Zp = np.pi/32*(8**4-6**4)/8; hc = used('B10.핀 팔'); sb = used('B10.핀 밑'); su = used('B10.핀 위'); pl = used('B10.기둥 길이'); a('B10', f'가운데 카본 핀 Ø8/6 휨: 옆힘 {HN} N, 팔 {hc:.1f}', HN*hc/Zp, 200., 2., nm); a('B10', f'핀 밑 물림 {sb:.1f} mm 눌림 (벽 1.5 이상인 길이만)', 6*HN*(FT['glide_h']+sb/2)/(8*sb**2), PLA, 1.8, nm); a('B10', f'핀 위 물림 {su:.1f} mm 눌림', 6*HN*(hc+su/2)/(8*su**2), PLA, 1.8, nm); a('B10', f'기둥이 봉 안을 누름 {pl:.0f} mm', 6*HN*(TU['rod_h']+pl/2)/(used('B10.기둥', FT['post_D'])*pl**2), PLA, 1.8, nm)
Ls = Lg['stop']['L']; gc = used('B11.접착'); lp = used('B11.턱'); sn = '눌린 다리를 갑자기 놓을 때 800 N (최종 검사의 추정, 멈춤이 100 N/mm 쯤 물렁해야 맞음. 더 딱딱하면 더 셈). 접착 한계 1.25 에 가장자리 몰림 2배가 이미 들어 있음'
a('멈춤 고리', f'봉에 붙은 접착 {Ls:g} mm, 800 N', 800/(np.pi*16*Ls), EP, 2., sn); a('B11', f'마개 접착 {gc:g} mm 혼자, 800 N (부싱 안 셈)', 800/(np.pi*leg*gc), EP, 2., sn); a('B11', f'마개 턱 {lp:g} mm 뜯김, 800 N', 800/(np.pi*18*lp), SH, 1.8, sn)
K_ = P['pin']; y0, y1 = K_['y']; ym = (y0+y1)/2; n_ = '뿌리 핀 418 N 위아래, 날개 비틀림 33 N.m (배치 담당 2026-12-27)'; T_ = K_['N']*(ym-32.6)/11; bl = used('B8R.핀 길이', y1-y0); r_ = used('B8R.지붕'); f_ = used('B8R.바닥'); h_ = used('B8R.잠금 자리'); w_ = used('B8R.M3')
a('B8R', f'핀 구멍 눌림 (길이 {bl:.1f}, 가운데 y {ym:.1f})', K_['N']/(14*bl), PLA, 1.8, n_)
for nm_, t in (('위 지붕 (잠금 나사 구멍 뺌)', r_), ('밑 바닥', f_)): a('B8R', f'핀 {nm_} 평균 {t:.2f} mm 휨, 폭 {K_["bore"]} 단순 보, 고르게 눌림', K_['N']*K_['bore']/8/(bl*t*t/6), PLA, 1.8, n_+'. 양끝이 옆살에 이어진 도움은 안 셈')
a('B8R', '핀 옆살 두 줄 당김', K_['N']/(2*bl*used('B8R.옆살')), PLA, 1.8, n_); a('B8R', f'옆판 M3 나사 두 개만 셈: 당김 합 {T_:.0f} N (팔 11 mm), 머리·너트 밑 눌림', T_/2/(np.pi/4*(5.5**2-3.4**2)), PLA*2, 1.8, n_+'. 눌림 40 MPa 가정'); a('B8R', f'같은 나사, 전단 (구멍 눌림, 물린 길이 {w_:.1f})', K_['N']/2/(3*w_), PLA, 1.8, n_); a('B8R', f'잠금 나사 구멍 눌림, 날개를 {K_["pull_N"]} N 으로 뺌', K_['pull_N']/(3*h_), PLA, 1.8, 'C 담당 값')
OUT.mkdir(exist_ok=True); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R, walls=USED), open(OUT/'strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for k in R: print('  ' if k['ok'] else '!!', k['part'], '|', k['check'], '|', k['load'], '/', k['limit'], '| SF', k['sf'], '>=', k['need'])
bad = [k for k in USED if not k['ok']]; old = walls.stl_same(); ng = [k['part'] for k in R if not k['ok']]; print('쓴 살 두께', len(USED), '개 가운데 잰 값보다 유리한 것:', bad); print('옛 STL:', old); print('합격선 아래:', ng); sys.exit(1 if bad or old or ng else 0)
