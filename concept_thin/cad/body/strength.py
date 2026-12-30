"""몸통 출력물 손 검산 -> out/strength.json. python ../runjob.py 13 strength.py
살 두께는 walls.py 가 진짜 부품에서 잰 값. 계산에 쓴 값이 잰 값보다 유리하거나, 줄 하나라도 합격선 아래거나, stl/ 이 옛것이면 실패 (종료 코드 1)
세기는 가정 (시험 아님, concept_thin/joints.py 와 같음): PLA 20 MPa, 층 사이 전단 11.4, 에폭시-PLA 1.25 (5 에 반만 붙고 가장자리 2배). 합격선: PLA 평벽 1.5 / 뿌리 1.7 / 구멍 1.8 / 접착 2.0"""
from body_lib import *; import datetime, walls; V = walls.measure(); USED = []
DS = walls.design()
def used(k, val=None):      # k = 잰 자리, val = 식에 쓰려는 값. 정해 둔 값 (walls_design.json) 과 잰 값 가운데 불리한 쪽을 씀. 잰 값이 정해 둔 값이나 val 보다 0.05 넘게 나쁘면 실패
    q = V[k]; far = q['far']; m = q['v']; d = DS.get(k); w = max if far else min; g = m if d is None else w(m, d); worse = lambda x: m > x+.05 if far else m < x-.05
    if val is not None: g = w(g, val)
    USED.append(dict(wall=k, used=round(float(g), 3), measured=m, design=d, ok=d is not None and not worse(d) and (val is None or not worse(val)))); return max(float(g), 1e-6)
P = json.load(open(HERE/'params.json', encoding='utf8')); N, B = P['nose'], P['body']; PLA, SH, EP = 20., 11.4, 1.25; R = []; m_ = lambda s: sum(i['m'] for i in LAY['items'] if s in i['n'])
def a(part, what, val, lim, need, note=''): R.append(dict(part=part, check=what, load=round(float(val), 2), limit=lim, sf=round(lim/val, 2), need=need, ok=bool(lim/val >= need), note=note))
H = 118.; bc = N['motor']['bolt_circle']; M = H*(108+N['motor_x']); r = bc/2/np.sqrt(2); f = M/(4*r); t = N['plate_t']      # 프롭 (x -108) 을 옆이나 위로 118 N
e = used('B4.팔'); t = used('B4.판', t); hw_ = 1-.6*(1-3.2/t)**3; Ar = used('B4.레일 넓이'); Ar = Ar-.6*(Ar**.5-3.4)**2      # 속 40 %: 겉 8층 (1.6), 벽 4줄 (1.7) 은 꽉 참
a('B4', f'모터 판 {t} mm 휨 (속 40 %): 나사 하나 {f:.0f} N, 옆 살까지 {e:.1f} mm, 폭 12 만 셈', 6*f*e/(12*t*t)/hw_, PLA, 1.8, '프롭 자리를 손으로 118 N')
a('B4', '판과 옆볼 사이, 층 사이로 당겨짐: 레일 4개, 위아래 간격 20', M/20/2/Ar, SH, 1.7, '같은 하중'); a('B4', '모터 나사 머리 밑 눌림 (M3, 5.5-3.4)', f/(np.pi/4*(5.5**2-3.4**2)), PLA*2, 1.8, '눌림 40 MPa 가정')
Kt = 34*t**3/3*1000/61*hw_/1e3; T1 = Kt*np.radians(1.); a('B4', f'두 옆판이 서로 1도 비틀릴 때 앞판 비틀림: 받침이 무르므로 {T1:.1f} N.m 만 걸림 ({Kt:.0f} N.m/rad)', T1*1e3*3/(34*t*t)/hw_, PLA, 1.7, '손 계산. 배치 담당과 합의: 받침은 옆판 비틀림을 안 나눠 받는 것으로 셈 (모터 받침 일만 함)')
W = m_('배터리 VEGA')*1e-3*9.81; Y = IF['keel']['y']-IF['keel']['t']/2
LC = LAY['loads']['landing']['cases']; G1, G2 = LC[0]['g'], LC[1]['g']
for g, nm in ((G1, f'착지 3.6 km/h {G1} g'), (G2, f'참고: 착지 7.2 km/h {G2} g')):
    F_ = W*g; need = 1.5 if g == G1 else 0.; a('B5', '바닥판 2 mm 휨 (배터리가 고르게 누른다고 봄, 창 두 개 뺀 폭 67.5)', F_*2*Y/8/(used('B5.폭')*used('B5.바닥')**2/6), PLA, need, nm); a('B5', f"너트 구멍 눌림 M3 6개, 너트 밑 두께 {used('B5.귀'):.2f}", F_/6/(3*used('B5.귀')), PLA, 1.8 if g == G1 else 0., nm)
a('B5', '멈춤턱 2.5 mm 휨 (배터리 앞뒤 3 g, 턱 두 개 11 mm, 높이 7)', 6*W*3/2*(1+used('B5.턱 높이')/2)/(used('B5.턱 폭')*used('B5.턱')**2), PLA, 1.7, '3 g 가정. 끈은 안 셈')
Mb = H*(150+108); a('B1-B2', '이음 혀 접착: 배와 옆 둘레 233, 폭 12, 앞을 118 N 으로 듦, 높이 45', Mb/45/(used('이음.둘레')*used('이음.길이')/2), EP, 2., '옆판이 없다고 본 값 (실제로는 옆판이 대부분 받음)')
q = .5*1.225*(100/3.6)**2; cp = 1.; w = q*cp*1e-6
n = 8; A = .185*.2
for k in ('CF', 'CR'): a(k, '나사 머리 밑 뜯김 (나사 8개, 하나에 두 배 몰림)', 2*q*A/n/(np.pi*6.6*used(k+'.머리 밑')), SH, 1.8, f'덮개 전체 {q*A:.0f} N')
for k in ('HB', 'HA'): a(k, '나사 하나가 반을 받음: 머리 밑 뜯김', q*.066*.17/2/(np.pi*6.6*used(k+'.머리 밑')), SH, 1.8)
a('B0', '나사 머리 밑 (가장 얇은 곳) 구멍 눌림: 덮개를 50 N 으로 당기는 것을 나사 4개 중 2개가 받음', 50/2/(3*used('B0.머리 밑')), PLA, 1.8, '손힘 가정'); a('B0', '같음, 나사 하나 25 N: 머리 밑 바닥 층 사이 당김, 2 mm 평균 (검사 담당의 z 80 모서리 입체 풀이: 100 N 에 21 MPa)', 21*.25, SH, 1.8, '값을 옮겨 적음'); a('B0', '같음, 당김 (100 N 에 25.2 MPa)', 25.2*.25, PLA, 1.8, '값을 옮겨 적음'); a('B3', '나사 2개 구멍 눌림, 뒤로 50 N 당김 (벽 2.1)', 50/2/(3*used('B3.머리 밑')), PLA, 1.8, '손힘 가정')
a('E7', '플러그 받침: 위에서 60 N 으로 누름. 다리와 벽에 걸친 판과 살대, 가장 약한 단면', 60*used('E7.팔')/used('E7.단면'), PLA, 1.7, '60 N 가정')
import legparts as LG
Lg = P['legs']; FT, TU, E, Q_ = Lg['foot'], Lg['tube'], Lg['elbow'], Lg['load']; HN = Q_['foot_h']; FV = Q_['foot_v']; nm = '착지 3.6 km/h (제안 값)'; bar, leg = Lg['hoop']['bar'][0], Lg['hoop']['leg'][0]
def zmin(m, o, ax):      # m 을 점 o 에서 ax 에 수직으로 자른 면의 가장 작은 단면 계수 (서로 수직인 두 방향, z 위가 첫째)
    ax = np.array(ax)/np.linalg.norm(ax); e = np.cross([0, 0, 1.], ax); R_ = np.array([e, [0, 0, 1.], ax]); R_ = R_ if np.linalg.det(R_) > 0 else np.array([-e, [0, 0, 1.], ax]); c = m.transform(np.c_[R_, -R_@np.array(o)]).slice(0.); A = Sx = Sy = Ix = Iy = 0.
    for p in c.to_polygons(): x, y = p.T; X, Y = np.roll(x, -1), np.roll(y, -1); k = x*Y-X*y; A += k.sum()/2; Sx += ((x+X)*k).sum()/6; Sy += ((y+Y)*k).sum()/6; Ix += ((x*x+x*X+X*X)*k).sum()/12; Iy += ((y*y+y*Y+Y*Y)*k).sum()/12
    cx, cy = Sx/A, Sy/A; b = c.bounds(); return min((Ix-A*cx*cx)/max(b[2]-cx, cx-b[0]), (Iy-A*cy*cy)/max(b[3]-cy, cy-b[1]))
for xb in Lg['bolt']['seat']:
    h, e = used(f'B7.휨 자리 {xb}'), used(f'B7.휨 팔 {xb}'); a('B7', f"안장 x {xb}: 볼트에서 관까지 휨. 볼트 줄마다 속 찬 폭 8 만 셈, 높이 {h:.1f}, 팔 {e:.1f}, 볼트 {Q_['screw']} N", 6*Q_['screw']*e/(8*h*h), PLA, 1.7, nm); a('B7', f'안장 x {xb}: 볼트 머리 위 살 뜯김', Q_['screw']/(np.pi*7*used(f'B7.머리 위 {xb}')), SH, 1.7, nm)
    h = used(f'B8.너트 밑 {xb}'); a('B8', f'블록 x {xb}: 너트 밑 살 {h:.2f} mm 뜯김', Q_['screw']/(np.pi*7*h), SH, 1.8, nm)
for i, c in enumerate('FR'):
    M_, u = LG.frame(i); m = load(f'B9{c}').transform(np.linalg.inv(np.vstack([M_, [0, 0, 0, 1]]))[:3]); a('B9'+c, f"꺾쇠 다리 물림 뿌리 (s {TU['leg_s0']+1:.0f}) 휨 {Q_['elbow']} N.m", Q_['elbow']*1e3/zmin(m, u*(TU['leg_s0']+1), u), PLA, 1.7, nm+', CAD 단면')
g_ = used('B9F.물림'); used('B9R.물림', g_); a('B9', f"다리관이 물림 {g_:.0f} mm 벽을 누름 {Q_['leg']} N.m", 6*Q_['leg']*1e3/(leg*g_**2), PLA, 1.8, nm); gl = used('B9F.가로관 접착', E['sleeve_y1']-E['sleeve_y0']); used('B9R.가로관 접착', gl); a('B9', f"가로관 접착 {gl:.0f} mm 비틀림 {Q_['bar_t']} N.m", 2*Q_['bar_t']*1e3/(np.pi*bar**2*gl), EP, 2., nm)
FE = json.load(open(OUT/'elbow_fe.json', encoding='utf8')); fresh = lambda part, now, then, tol: a(part, f'입체 풀이가 지금 모양과 같은가 (무게 차이 g). 다르면 다시 풀 것', max(abs(now-then), 1e-3), tol, 1.)
def thin(*ks):      # 풀이 뒤에 살이 얇아졌으면 응력을 두께 제곱으로 키움 (구멍이 나면 실패)
    return max(1., max((DS.get(k, 1e9)/used(k))**2 for k in ks))
for c in 'FR':
    cg = load('B9'+c).volume()*RHO; ks = {h: FE.get(f'최종 {c} {h}') for h in ('0.666667', '0.5')}; assert all(k and k['M_Nm'] == Q_['elbow'] for k in ks.values()); fresh('B9'+c, cg, ks['0.5']['cad_g'], .1); fresh('B9'+c, cg, ks['0.666667']['cad_g'], .1); tk = thin(f'B9{c}.가로관 벽', f'B9{c}.다리관 벽', f'B9{c}.가로관 온 둘레', f'B9{c}.관 사이 살')
    for pre, need, ds in (('', 1.7, '정확히 2.0 mm 평균'), ('칸 하나: ', 1.2, '가장 센 칸 하나')):
        w = max((r[(pre+n).replace(': 가장 센', ':')]['MPa']/lim, f'{d}, 칸 {h}', n, r[(pre+n).replace(': 가장 센', ':')]['MPa'], lim) for h, k in ks.items() for d, r in k['res'].items() for n, lim in (('가장 센 당김', 20.), ('층 사이 당김', 11.4), ('층 사이 미끄럼', 11.4))); a('B9'+c, f"꺾쇠 3차원 풀이 {Q_['elbow']} N.m ({w[1]}): {w[2]}, {ds}", w[3]*tk, w[4], need, nm+f". 벽: 가로관 둘레 {V[f'B9{c}.가로관 벽']['v']}, 다리관 둘레 {V[f'B9{c}.다리관 벽']['v']} mm")
    for sf, what in ((' 무름', '무른 풀'), (' 마른입구', '입구 5 mm 에 풀이 안 묻음'), (' 끝면붙음', '관 끝면까지 붙음 (바닥 모서리에 풀을 두를 때)'), (' 빈지붕', '위쪽과 관 끝 틈에 풀이 하나도 안 참')):      # 풀이 나쁠 때도 같은 합격선
        kv = {h: FE.get(f'최종 {c} {h}{sf}') for h in ks}; assert all(k and k['M_Nm'] == Q_['elbow'] for k in kv.values()), sf; [fresh('B9'+c, cg, k['cad_g'], .1) for k in kv.values()]
        for pre, need, ds in (('', 1.7, '정확히 2.0 mm 평균'), ('칸 하나: ', 1.2, '가장 센 칸 하나')):
            w = max((r[(pre+n).replace(': 가장 센', ':')]['MPa']/lim, f'{d}, 칸 {h}', n, r[(pre+n).replace(': 가장 센', ':')]['MPa'], lim) for h, k in kv.items() for d, r in k['res'].items() for n, lim in (('가장 센 당김', 20.), ('층 사이 당김', 11.4), ('층 사이 미끄럼', 11.4))); a('B9'+c, f"같음, {what} ({w[1]}): {w[2]}, {ds}", w[3]*tk, w[4], need, '풀이 조건만 다름')
from saddle_fe import seat, I_, EC, EA, Bar; pk = '최댓값: 관을 스프링 바닥 위의 보로 풂 (바닥 1500~6000 N/mm/mm 가정, 가장 나쁜 것)'
s0 = max(used('B9F.물림 시작'), used('B9R.물림 시작')); a('B9', f'다리관 물림 {g_:.1f} mm, 눌림 최댓값', seat(20, [(s0, s0+g_)], lambda s: EC*I_(20, 18), {60: (HN, Q_['leg']*1e3-HN*(60-s0-1))}, s0, 60), PLA, 1.8, pk); a('B9', f'가로관 물림 {gl:.0f} mm, 눌림 최댓값', seat(20, [(205-gl, 205)], Bar, {120: (150, Q_['elbow']*1e3)}, 120, 205), PLA, 1.8, pk)
for c in 'FR':
    t = used(f'B9{c}.관 사이 살'); a('B9'+c, f'다리관과 가로관 사이 살 {t:.2f} mm: 다리 축 힘 {FV} N 이 관 접착 없이 뚫음', FV/(np.pi*20*t), SH, 1.7, nm+', 풀은 안 셈')
    n_c = min(33., used(f'B7{c}.관 자리 길이')); sp_ = [(-94, -94+n_c), (94-n_c, 94)]; Me = Q_['bar']*1e3-FV*66
    q1 = max(seat(20, sp_, Bar, {-160.: (FV, -Me), 160.: (FV, Me)}, -160, 160, .15), seat(20, sp_, Bar, {160.: (FV, Me)}, -160, 160, .15)) if n_c > 1 else 1e6; a('B7'+c, f'가로관이 안장을 누름, 최댓값 (한쪽 닿는 길이 {n_c:.0f} mm, 틈 0.15)', q1, PLA, 1.8, pk+'. 두 다리와 한 다리 가운데 나쁜 것')
    lb_ = used(f'B7{c}.가로관 접착'); T_ = Q_['bar_t']*1e3; a('B7'+c, f'가로관과 안장의 접착 {lb_:.0f} mm 비틂 (두 다리 {2*T_/1e3:.1f} N.m)', 2*2*T_/(np.pi*bar**2*lb_), EP, 2., nm+'. 구멍 전체에 바를 때. 양 끝 33 mm 씩만 바르면 1.0')
gb = used('B9F.물림'); used('B9R.물림', gb); a('B9', f'다리관이 꺾쇠에서 빠짐: 물림 {gb:.1f} mm 접착, 800 N', 800/(np.pi*leg*gb), EP, 2., '눌린 다리를 갑자기 놓을 때 멈춤 고리가 치는 힘 (추정)')
lp_ = used('B10.기둥 길이'); a('B10', f'기둥과 봉의 접착 {lp_:.0f} mm 가 빠짐, 400 N', 400/(np.pi*13.7*lp_), EP, 2., '같은 순간, 발 무게 몫을 봉·발의 반으로 봄 (가정)')
a('E', '전장 받침 바닥 접착: 가장 무거운 것 150 g, 풀 닿는 넓이 300 mm2 로 봄', .15*9.81*G1/300, EP, 2., '넓이와 무게는 넉넉한 가정'); a('껍질', f'옆판 밑변과 배 껍질의 접착: 껍질·덮개 0.40 kg x {G1} g, 풀 줄 2 개 x 250 x 2 mm', .4*9.81*G1/1000, EP, 2., '배치 담당이 푼 옆판 비틀림에서 껍질이 나르는 4~9 N.m 도 함께: '+f'{(.4*9.81*G1+9e3/63)/1000:.2f} MPa')
[used(f'B8F.M3 {x}') for x in (34, 70, 106)]; used('B8F.두께'); BF = json.load(open(OUT/'block_fe.json', encoding='utf8'))
for c in 'FR':      # 블록: 진짜 G-code 벽의 입체 풀이 (block_fe.py). 하중 = 볼트 둘 다 / 한 볼트가 당기고 반대 끝을 안장이 밀어 올림
    ks = {h: BF[f'{c} {h}'] for h in ('0.666667', '0.5')}; [fresh('B8'+c, load('B8'+c).volume()*RHO, k['cad_g'], .1) for k in ks.values()]; rs = [(f'{d}, 칸 {h}', r) for h, k in ks.items() for d, r in k['res'].items()]
    v, d, r = max(((max(r['눌림_평균_MPa'].values()), d, r) for d, r in rs), key=lambda q: q[0]); a('B8'+c, f'옆판 나사가 구멍을 누름, 나사마다 평균 ({d}, 나사 힘 {max(np.hypot(*q) for q in r["나사힘_xz"].values()):.0f} N)', v, PLA, 1.8, nm+', 입체 풀이의 나사 힘'); v, d = max((max(r['눌림_MPa'].values()), d) for d, r in rs); a('B8'+c, f'같음, 가장 센 깊이 2.0 mm 만 ({d})', v, PLA, 1.8, '눌림 한계 20 MPa (당김과 같은 값, 안전한 쪽 가정)')
    for pre, need, ds in (('', 1.7, '2 mm 평균'), ('칸 하나: ', 1.2, '가장 센 칸 하나')):
        for n in ('가장 센 당김', '층 사이 당김', '층 사이 미끄럼'): v, d = max((r[(pre+n).replace(': 가장 센', ':')]['MPa'], d) for d, r in rs); a('B8'+c, f'입체 풀이 {n} ({d}), {ds}', v, PLA if n == '가장 센 당김' else SH, need, nm+'. 너트 홈은 에폭시로 채운 것으로 봄')
SA_ = json.load(open(OUT/'saddle_audit.json', encoding='utf8')); import hashlib
same = hashlib.sha256((HERE/'3mf/8_안장.3mf').read_bytes()).hexdigest() == SA_['sha256']; a('B7', '안장 2 mm 평균 풀이가 끝난 값인가', 1. if SA_['상태'].startswith('2 mm 평균은 확정') else 1e6, 1., 1.); a('B7', '검사 담당이 푼 안장 파일과 지금 3mf 가 같은가', 1. if same else 1e6, 1., 1.)
for c in 'FR':
    for n, v in SA_['res']['B7'+c].items(): a('B7'+c, f"안장 입체 풀이 (검사 담당, 진짜 G-code 0.6 과 0.5 mm 가운데 나쁜 것) {n} ({v['하중']})", 1/v['SF'], 1., 1.7, nm+'. 한계에 대한 비율')
    q_ = SA_['칸 하나']['B7'+c]; a('B7'+c, f"**열린 미달** 안장 입체 풀이, 가장 센 칸 하나 (조금만 찬 칸까지. 반 넘게 찬 칸만 보면 {q_['반넘게']}, 블록 받침을 빼면 {q_['블록 받침 없이']})", 1/q_['SF'], 1., 1.2, nm+'. 한계에 대한 비율. 풀이가 만든 값일 가능성이 크지만 증명 안 됨. 다리 시험 뒤에만 출력을 풂'); a('B7'+c, '얇은 벽 0.5 mm 의 좌굴: 적어도 이만큼 (검사 담당의 평판 풀이, 이음 스프링 3 N/mm 가정)', 1/SA_['좌굴']['B7'+c], 1., 1.5, nm+'. 한계에 대한 비율.')
Zp = np.pi/32*(8**4-6**4)/8; hc = used('B10.핀 팔'); sb = used('B10.핀 밑'); su = used('B10.핀 위'); pl = used('B10.기둥 길이'); a('B10', f'가운데 카본 핀 Ø8/6 휨: 옆힘 {HN} N, 팔 {hc:.1f}', HN*hc/Zp, 200., 2., nm); a('B10', f'핀 밑 물림 {sb:.1f} mm 눌림 (벽 1.5 이상인 길이만)', 6*HN*(FT['glide_h']+sb/2)/(8*sb**2), PLA, 1.8, nm); a('B10', f'핀 위 물림 {su:.1f} mm 눌림', 6*HN*(hc+su/2)/(8*su**2), PLA, 1.8, nm); a('B10', f'기둥이 봉 안을 누름 {pl:.0f} mm', 6*HN*(TU['rod_h']+pl/2)/(used('B10.기둥', FT['post_D'])*pl**2), PLA, 1.8, nm)
Ep = EC*I_(8, 6); y_ = FT['glide_h']; a('B10', '핀 위아래 물림, 눌림 최댓값', seat(8, [(y_, y_+sb), (hc, hc+su)], lambda s: Ep, {y_: (HN, -HN*y_)}, y_, y_+38), PLA, 1.8, pk); a('B10', '같음, 아래 물림이 없다고 볼 때 (발이 찌그러짐)', seat(8, [(hc, hc+su)], lambda s: Ep, {y_: (HN, -HN*y_)}, y_, y_+38), PLA, 1.8, pk); a('B10', '기둥이 봉 안을 누름, 최댓값', seat(13.7, [(TU['rod_h'], TU['rod_h']+pl)], lambda s: 2700*I_(13.7, 8.3)+Ep, {20.: (HN, -HN*20.)}, 20, TU['rod_h']+15), PLA, 1.8, pk)
Ls = Lg['stop']['L']; gc = used('B11.접착'); lp = used('B11.턱'); sn = '눌린 다리를 갑자기 놓을 때 800 N (최종 검사의 추정, 멈춤이 100 N/mm 쯤 물렁해야 맞음. 더 딱딱하면 더 셈). 접착 한계 1.25 에 가장자리 몰림 2배가 이미 들어 있음'
a('멈춤 고리', f'봉에 붙은 접착 {Ls:g} mm, 800 N', 800/(np.pi*16*Ls), EP, 2., sn); a('B11', f'마개 접착 {gc:g} mm 혼자, 800 N (부싱 안 셈)', 800/(np.pi*leg*gc), EP, 2., sn); a('B11', f'마개 턱 {lp:g} mm 뜯김, 800 N', 800/(np.pi*18*lp), SH, 1.8, sn)
used('B8R.M3'); used('B8R.두께'); cl = used('B8R.핀 빈틈'); a('B8R', f'뿌리 핀이 안 닿음: 빈틈 {cl:.1f} mm (핀이 움직이는 몫 1 미만)', 1., cl, 1., '옆판 가까이라 핀 움직임이 작음')
F3 = max(np.hypot(*r['나사힘_xz']['x 337']) for h in ('0.666667', '0.5') for r in BF[f'R {h}']['res'].values()); a('덧판 (핀 밖)', f'x 337 구멍을 나사가 누름 {F3:.0f} N, 두께 2.5', F3/7.5, 300., 2., '카본 눌림 300 MPa 가정'); import keel as KL_; qs, HS_, ts, _, _ = KL_.shapes()['덧판_뒤밖_2.5']; cut_ = lambda x: (qs^CrossSection.square((.05, 300)).translate((x, 0))).bounds()[1::2]; ed = min(abs(v-71.) for v in cut_(337.))-1.7
zl, zh = cut_(320.); hh = next(h for h in HS_ if h['x'] == 320.); A1, A2 = zh-zl, hh['d']; c1 = (zl+zh)/2; cc = (A1*c1-A2*hh['z'])/(A1-A2); I_s = A1**3/12+A1*(c1-cc)**2-A2**3/12-A2*(hh['z']-cc)**2; Ws = ts*I_s/max(zh-cc, cc-zl)      # 도면 모양의 진짜 단면 (구멍이 가운데에서 비켜 있는 것까지)
a('덧판 (핀 밖)', f'같음, 구멍에서 가장 가까운 끝까지 살 {ed:.1f} 뜯김 두 면', F3/(2*ed*ts), 70., 2., '판 안 전단 70 MPa 가정'); a('덧판 (핀 밖)', 'x 320 나사가 덧판을 누름: x 300, 320 두 나사가 지렛대로 버팀 (풀은 안 셈)', F3*37/20/7.5, 300., 2., '손 계산'); a('덧판 (핀 밖)', f'x 320 구멍 자리의 휨, 도면 높이 {zh-zl:.2f} (구멍 3.4 뺌), 두께 2.5, 덧판 혼자', F3*17/Ws, 200., 2., '옆판의 도움은 안 셈')
JF = {'칸 4': 'haN4', '칸 3': 'haN3', '뚜껑 HA 칸 2': 'haN2', '덮개와 뚜껑 칸 2': 'final2'}; JT = {h: json.load(open(OUT/f'joint_{f}.json', encoding='utf8')) for h, f in {**JF, '붙은 리브, 칸 3': 'slvG3', '붙은 리브, 칸 4': 'slvG4'}.items()}      # 몸통 + 덮개 + 뚜껑을 이어 붙인 얇은 판 풀이 (joint_fe.py). OLD = final2 는 B2 의 어깨 띠를 두껍게 하고 HA 앞 가장자리를 바꾸기 전의 풀이라 B2 와 HA 는 안 셈. 몸통 리브 (y 105) 가 스파 둘레로 도는 것과 안 도는 것 둘 다 합격해야 함 (스파와 리브의 풀은 정해진 것이 없음). 안 도는 것도 풂
OLD = ('덮개와 뚜껑 칸 2',); now = {k: v*RHO for k, v in dict(B12=load('B1').volume()+load('B2').volume(), **{k: load(k).volume() for k in ('CF', 'CR', 'HB', 'HA')}).items()}
for k, v in now.items(): fresh('B1+B2' if k == 'B12' else k, v, max((j_['cad_g'][k] for h_, j_ in JT.items() if k not in ('B12', 'HA') or h_ not in OLD), key=lambda g: abs(g-v)), .1)
for h, j_ in JT.items():
    ca = {k: v for k, v in j_['res'].items() if k.startswith(('실제 양', '착지'))}; assert any('위 돌풍' in k and '안 높음' in k for k in ca); inf = {k: v for k, v in j_['res'].items() if k.startswith(('2차원', '참고'))}; low = lambda q, p_, w='SF': min(((k, v[p_]) for k, v in q.items()), key=lambda t: t[1][w])
    for p_ in [q for q in ('B1', 'B2', 'CF', 'CR', 'HB', 'HA') if q not in ('B2', 'HA') or h not in OLD]:
        k, v = low(ca, p_); a(p_, f"이어 붙인 풀이 ({h}) 비행과 착지: {k}, {v['how']}, 자리 {v['at']}", 1/v['SF'], 1., 1.5, '한계 (당김 20, 층 사이 11.4 MPa) 에 대한 비율, 2 mm 평균. 압력 = 그 자리 실제 양력에 맞춘 XFOIL x 1.1')
        k, v = low(ca, p_, '칸하나'); a(p_, f"같음, 가장 센 칸 하나 ({h}): {k}", 1/v['칸하나'], 1., 1.2, '한계에 대한 비율')
        if inf: k, v = low(inf, p_); a(p_, f'참고: 2차원 압력 그대로나 고른 Cp 1 ({h}): {k}', 1/v['SF'], 1., 0., '실제 양력보다 크게 잡은 하중')
        if '붙은' in h: continue
        fg = {k: v for k, v in j_['res'].items() if k.startswith(('손가락', '누름'))}; assert len(fg) > 60; k, v = low(fg, p_); a(p_, f"뚜껑을 닫고 1 kg 으로 누름 ({h}): {k}, 자리 {v['at']}", 1/v['SF'], 1., 1., '손으로 다루는 하중. 바닥 값 1.0 은 1.5 에 못 미친 뒤에 총괄이 정한 것 (2026-12-28). 누르지 말 것')
        if p_ in ('HB', 'HA'): a(p_, f'**열린 미달** 같음, 원래 합격선 1.5 ({h})', 1/v['SF'], 1., 1.5, '비행 하중이 아니라 손 하중이라 보강하지 않음. 뚜껑에 누르지 말 것 이라고 적음')
        sc_ = {k: v for k, v in j_['res'].items() if k.startswith('나사')}; k, v = low(sc_, p_); a(p_, f'뚜껑 나사를 10 N 으로 누르며 조임 ({h}): {k}', 1/v['SF'], 1., 1.5, '육각 렌치로 누르는 힘은 가정')
for n, fs_ in (('B0', ('nose_fe_3', 'nose_fe_2')), ('B3', ('ridge_fe_3', 'ridge_fe_2'))):
    for f_ in fs_: J_ = json.load(open(OUT/f'{f_}.json', encoding='utf8')); 'cad_g' in J_ and fresh(n, load(n).volume()*RHO, J_['cad_g'], .1); k, v = min(((k, v) for k, v in J_['res'].items() if isinstance(v, dict)), key=lambda q: q[1]['SF']); a(n, f"얇은 판 풀이 ({f_}): 가장 낮은 것 {k}", 1/v['SF'], 1., 1.5, '한계에 대한 비율')
for h, f_ in (('칸 3', 'lipQ3'), ('덮개 칸 2', 'open2')):      # 뚜껑 두 개를 뗀 채 덮개를 1 kg 으로 (배터리 갈 때)
    J_ = json.load(open(OUT/f'joint_{f_}.json', encoding='utf8')); fg = {k: v for k, v in J_['res'].items() if k.startswith('누름')}; assert len(fg) > 40
    for n in [q for q in ('B1', 'B2', 'CF', 'CR') if q != 'B2' or f_ != 'open2']:
        k, v = min(((k, v[n]) for k, v in fg.items()), key=lambda t: t[1]['SF']); n in ('CF', 'CR') and fresh(n, load(n).volume()*RHO, J_['cad_g'][n], .1); a(n, f"뚜껑을 뗀 채 덮개를 1 kg 으로 누름 ({h}): {k}, 자리 {v['at']}", 1/v['SF'], 1., 1., '손으로 다루는 하중, 바닥 값 1.0 (총괄 2026-12-28). 누르지 말 것')
for g_, w_ in (('slvG3', '붙은 리브'), ('haN3', '도는 리브')):      # B2 어깨 띠 (x 163~209, 나사 x 177 / 190 둘레): 그 자리만 잔 칸으로. 자른 끝은 전체 풀이의 옮김
    for h_ in ('2', '1.5', '1.25', '1'):
        for s_ in ('1', '-1'):
            J_ = json.load(open(OUT/f'sub_{g_}_{h_}_{s_}_158.json', encoding='utf8')); fresh('B2', load('B2').volume()*RHO, J_['b2_g'], .1); k = J_['res'][0]; t_ = f"어깨 띠만 잔 칸으로 ({w_}, 칸 {h_}, {'오른' if s_ == '1' else '왼'}쪽): {k['how']}, 자리 {k['at']}"
            a('B2', t_, 1/k['SF'], 1., 1.5, '한계에 대한 비율, 2 mm 평균'); a('B2', '같음, 가장 센 칸 하나: '+t_, 1/J_['칸하나_최저'], 1., 1.2, '한계에 대한 비율')
OUT.mkdir(exist_ok=True); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=R, walls=USED), open(OUT/'strength.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
for k in R: print('  ' if k['ok'] else '!!', k['part'], '|', k['check'], '|', k['load'], '/', k['limit'], '| SF', k['sf'], '>=', k['need'])
bad = [k for k in USED if not k['ok']]; old = walls.stl_same(); ng = [k['part'] for k in R if not k['ok']]; [print('!! 살', k['wall'], '| 정해 둔 값', k['design'], '| 잰 값', k['measured'], '| 비율', round(k['measured']/k['design'], 2) if k['design'] else '정해 둔 값 없음') for k in bad]; print('쓴 살 두께', len(USED), '개, 정해 둔 값보다 나쁜 것:', len(bad)); print('옛 STL:', old); print('합격선 아래:', ng); import approve; ap = approve.bad(); [print('!! 승인 목록과 다름 |', q) for q in ap]; sys.exit(1 if bad or old or ng or ap else 0)
