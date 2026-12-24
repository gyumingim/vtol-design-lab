"""6단계: 비행 시뮬용 계수표. aero_db.json (+ AERO_DB.md). 정지 리프트 프롭은 따로 (props_stopped) -> 프롭이 돌 때는 더하지 말 것."""
from aero_model import *
B = json.loads((RES/'s4_baseline.json').read_text(encoding='utf8')); KEY = ('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn'); OFF = dict(propA=0., propA0=0., propN=0.); R = lambda x: [round(float(v), 5) for v in x]
AL = [float(a) for a in list(range(-180, -90, 10))+list(range(-90, -20, 10))+list(range(-20, -10, 2))+list(range(-10, 25))+[26, 28, 30, 35, 40, 45, 50, 60, 70, 80, 90]+list(range(100, 181, 10))]; BE = [0., 2., 5., 10., 15., 20., 30., 45., 60., 75., 90.]; V0 = 19.17
def mir(v): return [v[0], -v[1], v[2], -v[3], v[4], -v[5]]      # β 부호 바꿈
st = {k: [] for k in KEY}; CLCD = []
for a in AL:
    row = [[total(a, b, V0, cfg=OFF)[k] for k in KEY] for b in BE]; r0 = row[0]; r0 = [r0[0], 0., r0[2], 0., r0[4], 0.]; full = [mir(r) for r in row[:0:-1]]+[r0]+row[1:]
    for i, k in enumerate(KEY): st[k].append(R(q[i] for q in full))
    CLCD.append(R((lambda q: (q['CL'], q['CD'], q['Cm']))(total(a, 0., V0, cfg=OFF))))
BF = [-b for b in BE[:0:-1]]+BE; print('정적 표', len(AL), 'x', len(BF))
ctl = {}
for n, D in (('ele', (-25, -20, -15, -10, -5, 0, 5, 10, 15, 20, 25)), ('rud', (0, 5, 10, 15, 20, 25)), ('ail', (0, 5, 10, 15, 20))):
    ctl[n] = dict(delta_deg=[float(d) for d in D] if n == 'ele' else [float(-d) for d in D[:0:-1]]+[float(d) for d in D], **{k: [] for k in KEY})
    for a in AL:
        z = total(a, 0., V0, cfg=OFF); q = [[total(a, 0., V0, cfg=OFF, **{n: float(d)})[k]-z[k] for k in KEY] for d in D]
        if n != 'ele': q = [[v[0], -v[1], v[2], -v[3], v[4], -v[5]] for v in q[:0:-1]]+q
        for i, k in enumerate(KEY): ctl[n][k].append(R(v[i] for v in q))
damp = {k: [] for k in ('CXq', 'CZq', 'Cmq', 'CYp', 'Clp', 'Cnp', 'CYr', 'Clr', 'Cnr')}
for a in AL:
    p, q = .02*2*V0/B_, .01*2*V0/C_; f = lambda om: total(a, 0., V0, om, cfg=OFF)
    for ax, om, h, out in (('q', (0, q, 0), .01, ('CX', 'CZ', 'Cm')), ('p', (p, 0, 0), .02, ('CY', 'Cl', 'Cn')), ('r', (0, 0, p), .02, ('CY', 'Cl', 'Cn'))):
        A, Z = f(om), f(tuple(-v for v in om)); [damp[m+ax].append(round((A[m]-Z[m])/2/h, 5)) for m in out]
ok = np.array([not 18 < a < 30 for a in AL])      # 꼬리·날개가 막 실속하는 18~30도는 작은 차분이 톱니 -> 양쪽 값 사이를 이음
damp = {k: [round(float(v), 5) for v in np.interp(AL, np.array(AL)[ok], np.array(q)[ok])] for k, q in damp.items()}
prop = {n: dict(CX=[], CZ=[], Cm=[]) for n in ('along', 'across')}
for a in AL:
    z = total(a, 0., V0, cfg=OFF)
    for n, pa in (('along', 0.), ('across', 1.)): t = total(a, 0., V0, cfg=dict(propang=pa)); [prop[n][k].append(round(t[k]-z[k], 5)) for k in prop[n]]
spd = [dict(V=v, dCX=round(total(2., 0., v, cfg=OFF)['CX']-total(2., 0., V0, cfg=OFF)['CX'], 5)) for v in (8., 12., 15., 19.17, 23., 28.)]
z = lambda a, b: total(a, b, 5., cfg=OFF); CdA = dict(뒤에서=z(180., 0.)['CX']*S_, 앞에서=-z(0., 0.)['CX']*S_, 옆에서=abs(z(0., 90.)['CY'])*S_, 위에서=abs(z(90., 0.)['CZ'])*S_)
U = B['불확실성_5_50_95']
# 옆바람 90도 요: 부품별 (꼬리 판 +, 몸통 +, 앞 프롭 -) 을 문헌 범위로 흔듦
rng = np.random.default_rng(3); q90 = {}
for _n, _c in (('전체', {}), ('앞프롭뺌', dict(propCN=0.)), ('몸통모멘트뺌', dict(kb=0.))): q90[_n] = total(0., 90., V0, cfg=dict(OFF, **_c))['Cn']
_p = total(0., 90., V0, cfg=OFF, parts=True)['mom']; PB = {n: float(v[2]) for n, v in _p.items() if abs(v[2]) > 1e-5}
MC90 = np.array([PB['꼬리']*rng.uniform(.75, 1.35)+PB['몸통·꼬리관']*rng.uniform(.5, 1.5)+PB['앞 프롭 (옆힘만)']*rng.uniform(.4, 1.6)+sum(v for n, v in PB.items() if n[:2] not in ('꼬리', '몸통', '앞 '))+rng.uniform(-.009, .009) for _ in range(20000)])
R90 = json.loads((RES/'s7_side90.json').read_text(encoding='utf8'))['점']; RS = {k: {q: round(v[q], 4) for q in ('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn') if q in v}|{'풀이': v['풀이'], '마디': v['마디'], '모델_같은조건': {q: round(z_, 4) for q, z_ in v['모델3판'].items()}} for k, v in R90.items()}
X90 = dict(값=st['Cn'][AL.index(0.)][-1], 부품별=PB, 범위_5_50_95=[round(float(np.percentile(MC90, q)), 4) for q in (5, 50, 95)], 흔든범위='꼬리 x0.75~1.35 (판 CN 0.7~1.25: 뒤쪽 판 그늘 ~ 한 장만 있을 때 가로세로비 0.4 판의 꼭대기 값, Torres-Mueller/Ortiz 2015), 몸통 x0.5~1.5, 앞 프롭 법선력 x0.4~1.6, 정상 RANS·격자 하나 (53만 마디)·빠진 부품 ±0.009', RANS=RS, RANS_설명='프롭 없음, 바람 방향 psi (0 맞바람, 90 오른쪽, 180 뒤바람), 받음각 0. 정상 풀이라 벗겨진 흐름은 어림', 상태='잰 값 없음. RANS·문헌 식과 비교함', 쓰는법='|옆미끄럼| 30도 넘는 곳과 |받음각| 30도 넘는 곳의 Cn·CY 에 배율 (범위/값) 을 곱해 양쪽 끝을 돌릴 것. 이런 곳의 Cm 은 ±0.05, Cl 은 ±0.015 를 더해 흔들 것 (RANS 와의 차이 + 격자·정상 풀이 오차, 추정)')
GR = json.loads((RES/'s5_rans.json').read_text(encoding='utf8'))
db = dict(meta=dict(stamp(), 판번호=3, 판='3판. 2판과 다른 점: (1) 벗겨진 V 꼬리 힘을 전체 바람 속도로 (옛 식은 판에 수직인 성분만 -> 옆바람 90도 요 0.6배였음), 판 90도 CN 1.25 -> 1.17 (Ortiz 외 2015), (2) 받음각 표를 ±180도로 넓힘 (뒤바람), (3) 뒤바람에서 몸통 요 모멘트 부호 고침, (4) 꼬리 판 CN 의 20~42도 곡선을 기체 RANS (psi 60·120·150) 에 맞춤, (5) 옆미끄럼 18도 넘으면 피치·롤 보정 더함 (RANS psi 60·90·120·150 에 맞춤), (6) 뒤바람 날개·몸통 항력·양력은 psi 180 RANS 한 점에 맞춤. 45도 점은 식을 정한 뒤 돌린 확인용. 받음각 -8~12도·옆미끄럼 10도 안은 그대로', 형상='지금 기체: 곧은 카본 틀 다리 (덮개 없음), 접이 이음, 리프트 프롭은 props_stopped 로 따로', RANS확인={k: dict(CL=v['CL'], CD=v['CD'], Cm=v['Cm'], 마디=v['마디']) for k, v in GR['풀이'].items() if k in ('A25_SA_a3', 'A20_SA_a3', 'A16_SA_a3', 'pac_SA_a3', 'pal_SA_a3')}, 격자오차='전체 CD .1305 → .1188 → .1187 (마디 27만·51만·89만). 겉으로는 수렴이지만 부위별로는 단조가 아님 (다리 .036/.034/.038, 날개 .053/.048/.046, 모터 .0145/.0129/.0115): 서로 상쇄. 격자 수렴했다고 하지 않음. RANS 항력 오차는 ±10 % 로 봄 (추정). 날개만 따로 보면 RANS 가 실험+양력선보다 30 % 넘게 큼 -> 날개 항력은 실험 기반 모델 값을 씀', RANS확인_설명='받음각 3도 반쪽 기체 (프롭 없음: A25·A20·A16 = 거침·중간·촘촘, pal/pac = 프롭 나란히/가로). 모델은 CL %.3f CD %.4f' % (GR['모델_a3_프롭없음']['CL'], GR['모델_a3_프롭없음']['CD']), 기준=dict(S_m2=S_, c_m=C_, b_m=B_, 기준점='무게중심: 코끝에서 279.8 mm (페이지 x 216.05), 배 밑에서 57.4 mm', rho=RHO, V_ref=V0, Re=V0*C_/NU), 질량_kg=M0['m'],
    뒤바람='옆미끄럼은 asin(v/V) 라 ±90 안. 바람 방향 psi (0 앞, 90 오른쪽, 180 뒤) 가 90 을 넘으면 받음각 ±180, 옆미끄럼 180-psi. 받음각은 atan2(w,u) 라 ±180 에서 이어짐 (표 양 끝 값이 같음)', 축='몸축 FRD (x 앞, y 오른쪽, z 아래). 힘 = q S C, 모멘트 = q S b Cl, q S c Cm, q S b Cn. alpha = atan2(w,u), beta = asin(v/V)',
    조종부호='ele + = 두 러더베이터 뒷전 아래 (머리 숙임, Cm -). rud + = 오른쪽 판 뒷전 위·왼쪽 아래 (코 왼쪽, Cn -). ail + = 오른쪽 굴림 (Cl +). 러더베이터 오른쪽 = ele - rud, 왼쪽 = ele + rud (뒷전 아래 +), 합쳐 ±25 도 안',
    각속도='p b/2V, q c/2V, r b/2V 당. 무차원 값이 0.1 을 넘거나 V < 8 m/s 순항 방향 (|받음각|, |옆미끄럼| < 30도) 이면 그대로 쓰지 말 것 (CdA 로). 옆바람·뒤바람 호버는 V 가 작아도 static 을 쓸 것 (CdA 에는 모멘트가 없음)',
    합치는법='C = static(alpha,beta) + control(alpha,delta)*[beta 큰 곳은 cos^2 beta 로 줄임, 가정] + damping(alpha)*무차원각속도 + (리프트 프롭이 멈췄을 때만) props_stopped(alpha)',
    안들어간것='도는 리프트 프롭의 힘·바람 섞임, 앞 프롭 추력·바람 (꼬리 위 속도 증가), 땅 효과, 실속 이력, 흔들림(비정상)', 믿을범위={'-8~12도': '선형·실속 전: AVL·UIUC 실험에 맞춤', '12~20도': '실속 근처: 단면 실험 + 양력선, 좌우 비대칭 실속 없음 (추정)', '20도 넘음 / -8도 아래 / 옆미끄럼 20도 넘음': '문헌 평판·원통 모델 (Viterna, Hoerner). 추정, 힘 ±25 %, 모멘트 ±40 % 로 흔들 것'}),
  alpha_deg=AL, beta_deg=BF, static=st, static_설명='표[받음각][옆미끄럼]', CL_CD_Cm_beta0=CLCD, control=ctl, damping=damp, props_stopped=dict(설명='리프트 프롭 4개가 멈췄을 때 더하는 값. along = 날이 앞뒤로 나란히, across = 가로. 모르면 둘의 평균. 가로 범위: 프롭 하나 0.0017 (치수 어림) ~ 0.0054 m2 (RANS, 받음각 3도, 날 비틀림 12도 고정) -> across 값 x0.5~x1.55 로 흔들 것', **prop), speed_effect_dCX=spd,
  low_speed_CdA_m2={k: round(float(v), 4) for k, v in CdA.items()}, linear_alpha3=B['요약']['d'], uncertainty_5_50_95=U, crosswind_90deg=X90, uncertainty_설명=B['불확실성_범위'], stall=dict(CLmax_트림=B['요약']['CLmax'], 받음각=B['요약']['실속받음각'], 범위=U['CLmax'], 실속kmh=U['Vs']))
pathlib.Path(os.environ.get('DBOUT', HERE/'aero_db.json')).write_text(json.dumps(db, ensure_ascii=False), encoding='utf8'); print('저장', (HERE/'aero_db.json').stat().st_size//1024, 'KB', CdA)
