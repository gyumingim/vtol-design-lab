"""S7 착지 파손 확률 (방법 = PREREG_S7.md). 새 유한요소 풀이 없음. 새 형상을 다시 풀면 results_2m/fea_*.json 이 바뀌고 이 스크립트만 다시 돌리면 됨.
python study_s7/beam_table.py; python study_s7/superpos.py <pkl>; python study_s7/basis.py <pkl> 3 --var=카본다리; python study_s7/s7.py -> study_s7/s7.json"""
import os, json, datetime, hashlib, pathlib, subprocess, sys, time, numpy as np, pandas as pd; GEO = os.environ.get('S7_GEO', '')      # 2 = 12-25 고친 형상 (기저 basis2.npz, 몸통 결과 카본다리2, 새 허브)
H = pathlib.Path(__file__).resolve().parent; R = H.parent; A = R.parent/'vtol-design-lab-aero/study'; J = lambda p: json.load(open(p, encoding='utf8')); T0 = time.time(); NA = 100000; NS = 30000; rng0 = 20261225
IN = dict(몸통=R/'results_2m/fea_body.json', 작은부품=R/'results_2m/fea_local.json', 보=H/'beam_table.json', 겹침=H/'superpos.json', 기저=H/f'basis{GEO}.npz', 핀=H/'pins.json', 기저확인=H/f'basis{GEO}_check.json', 관절정적=R/'results_2m/fold_land.json', 온기체=R/'results_2m/fea_global.json', 세기=A/'lit/material_priors.json', 착지요약=A/'flight/landing_loads.json', 착지=A/'flight/results/landing_samples.csv.gz', 거친=A/'flight/results/landing_samples_rough.csv.gz')
FB, FL, BT, SP, PR, LL = (J(IN[k]) for k in ('몸통', '작은부품', '보', '겹침', '세기', '착지요약')); KEY = '칸 3.0 mm 고침: 카본다리'+GEO; WP, WN = 1113.1/15.6, 203.6/3      # 짐 있는 / 없는 무게 N (해석이 넣은 발 힘에서)
ST = '네 발 15.6 g 곧게 + 짐'; F4, F7 = '네 발 15.6 g + %s 끌림 0.4 + 짐', '참고 5 km/h 마찰 0.7 %s (10.6 g) + 짐'; N4, N7 = 15.6*WP, 10.6*WP
ONE = {'한 발 3 g + 옆 끌림 0.4': 3*WN, '한 발 3 g + 옆 끌림 0.4 + 짐': 3*WP, '참고 한 발 먼저 3.1 g 마찰 0.7 앞으로 + 짐': 3.1*WP, '참고 한 발 먼저 3.1 g 마찰 0.7 옆 + 짐': 3.1*WP}; DIR = ('뒤로', '앞으로', '옆으로')
c4 = lambda d: F4 % ('옆' if d == '옆으로' else d)
def flat(x):      # 경우 하나 -> {(곳, 종류): MPa}
    o = {}
    for a, b in x.get('부위', {}).items(): o.update({(a, k): b[k]['MPa'] for k in ('층 안', '층 사이') if k in b})
    for k in ('층 안', '층 사이'):
        if k in x and 'MPa' in x[k]: o['', k] = x.get('평균반지름1mm', x)[k]['MPa']
    if isinstance(x.get('뚜껑'), dict): o.update({('뒤 뚜껑', k): x['뚜껑'][k]['MPa'] for k in ('층 안', '층 사이') if k in x['뚜껑']})
    for j, nm in (('이음12_접착', '이음 1-2'), ('이음23_접착', '이음 2-3')):
        for a, b in x.get(j, {}).items(): o[f'{nm} {a}', '접착'] = b.get('MPa', b.get('전단MPa'))
    return o
B = {c: flat(x) for c, x in FB[KEY]['경우'].items() if '순간' not in c}; LOC = {}
for nm in ('붐 허브', 'V 꼬리 가운데 블록', '날개 뿌리 (핀·껍질)', '날개 뿌리 휨 (스파 따라)'): d = FL[nm]; h = min(d, key=lambda s: float(s.split()[1])); h = '칸 2.0 mm' if nm == '붐 허브' and not GEO else h; LOC[nm] = {c: {(nm, k): v for (_, k), v in flat(x).items()} for c, x in d[h]['경우'].items()}
for c in B:
    for d in LOC.values(): B[c].update(d.get(c, {}))
MODES = sorted(B[ST]); SUBMAP = {'꼬리 쪽 윗면·꼬리관 받침': ['몸통 3', '몸통 4 (꼬리관)'], '뒤 뚜껑 구멍 뒤 모서리': ['몸통 3'], '뒤 뚜껑 구멍 앞 모서리': ['클램프·핀 자리', '스파 통'], '몸통 2-3 이음·뒤 다리 자리': ['뒤 다리 자리', '몸통 2-3 이음'], '배터리 구멍 앞 모서리·코 나사': ['코 나사 자리', '배터리 뚜껑 구멍 둘레'], '핀 구멍·클램프 벽': ['클램프·핀 자리'], '앞 다리 자리': ['앞 다리 자리'], '이음 2-3 위쪽 (뚜껑 테두리)': ['몸통 2-3 이음'], '클램프 앞 뚜껑 테두리': ['클램프·핀 자리'], '이음 1-2 위쪽': ['몸통 1-2 이음 (고리)'], '스파 통 바닥': ['스파 통']}
fine = {m: 1. for m in MODES}
for s, cs in FB[KEY]['부분확대'].items():
    for c, hs in cs.items():
        if '순간' in c: continue
        for (a, k), v in flat(hs[min(hs, key=lambda q: float(q.split()[1]))]).items():
            for t in ([a] if a else SUBMAP[s]):
                m = (t, k)
                if m in fine and B[c].get(m): fine[m] = max(fine[m], v/max(B[c][m], .5))
sup = max(v['오차_RMS_퍼센트'] for v in SP['결과'].values())/100; KSUP = 1+(sup if sup > .05 else 0)
# 보 모델: 흔들림 비, 뒤 한 발 / 앞 한 발
V = np.array(BT['속도']); TB, SS = BT['표'], BT['정적']; tube = lambda o, w, t: np.array([TB[o][f'{w}|{v}']['관'][t] for v in V]); gg = lambda o, w: np.array([TB[o][f'{w}|{v}']['g'] for v in V]); SPAR, TAIL = '안쪽 스파 Ø20/18', '꼬리관 Ø22/20'
daf = lambda t: np.maximum(1, np.max([tube('지금', w, t)/(SS[f'지금|{w}'][t]*gg('지금', w)*BT['총N']) for w in ('곧게', '옆', '앞', '뒤')], 0)); DAF = {'스파': daf(SPAR), '꼬리': daf(TAIL), '관절': np.maximum(daf('관절 앞'), daf('관절 뒤'))}; KR = {a: max([1.]+[SS['지금|뒤 한 발'][t]/SS['지금|앞 한 발'][t] for t in ts]) for a, ts in dict(스파=[SPAR], 꼬리=[TAIL], 관절=['관절 앞', '관절 뒤']).items()}
grp = lambda m: '관절' if '허브' in m[0] else '꼬리' if m[0].startswith(('몸통 3', '몸통 4', 'V 꼬리')) else '스파'
def rate(m):      # (곧게, 기울기 3방향, 한 발) MPa/N
    r0 = B[ST][m]/N4; sl = [max(0, (B[c4(d)][m]/N4-r0)/.4, (B[F7 % d][m]/N7-r0)/.7) for d in DIR]; ms = [m]+[(a, m[1]) for a in ('앞 다리 자리', '뒤 다리 자리') if '다리 자리' in m[0]]; return r0, sl, max(B[c][q]/n for c, n in ONE.items() for q in ms)
def under(m):      # 볼록 한계 확인: 곧게 <= (앞+뒤)/2, 0.4 <= 곧게와 0.7 사이 직선. 실제/예측 의 최대
    r0 = B[ST][m]/N4; q = [r0/max((B[c4('뒤로')][m]+B[c4('앞으로')][m])/2/N4, 1e-9)] if B[ST][m] > .5 else []; q += [B[c4(d)][m]/N4/max(r0+.4/.7*(B[F7 % d][m]/N7-r0), 1e-9) for d in DIR if B[c4(d)][m] > .5]; return max([1.]+q)
UND = {m: under(m) for m in MODES}; RT = {m: rate(m) for m in MODES}; CB = {m: (UND[m] if UND[m] > 1.05 else 1.) for m in MODES}
# 다리: 발 하나의 힘으로. 앞뒤 끌림 / 옆 끌림
LG = {}
def legrate(src, nm, scale=1.):
    a = {c: flat(x) for c, x in src.items()}
    for k in ('층 안', '층 사이'):
        g = lambda c: max([v['', k] for q, v in a.items() if q == c or q == c+' (반대쪽 발)'] or [0]); r0 = g(ST)/(N4/4); q = [[(g(c4(d))/(N4/4)-r0)/.4 for d in DIR[:2]]+[(g(F7 % d)/(N7/4)-r0)/.7 for d in DIR[:2]], [(g(c4('옆으로'))/(N4/4)-r0)/.4, (g(F7 % '옆으로')/(N7/4)-r0)/.7]+[(g(c)/n-r0)/(.4 if '0.4' in c else .7) for c, n in ONE.items() if '앞으로' not in c]]; LG[nm, k] = (r0, max(0, *q[0]), max(0, *q[1]))
tl = FL['다리 틀 07·08']; tl = tl[min(tl, key=lambda s: float(s.split()[1]))]['경우']
for p, nm in (('앞 받침: ', '다리 틀 07 앞 받침'), ('뒤 받침: ', '다리 틀 07 뒤 받침')): legrate({c[len(p):]: x for c, x in tl.items() if c.startswith(p)}, nm)
d8 = FL['다리 모서리 08 잔 칸']; legrate(d8[min(d8, key=lambda s: float(s.split()[1]))]['경우'], '다리 모서리 08')
CT = [t for t in TB['지금']['곧게|1.0']['관'] if '관절' not in t]; ALL = MODES+list(LG)+[(t, '카본') for t in CT]; PROV = lambda m: '이음 1-2' in m[0] or '1-2 이음' in m[0] or '몸통 4' in m[0] or '08' in m[0]
def lift14():      # 착지 모델의 곧은 착지 최대 땅반력 (짐 0, 양력몫 0.67)
    q = sorted({(p['내려오는속도'], p['최대땅반력_N']) for p in LL['따로점'] if not p['짐g'] and p['양력몫'] == .67 and not (p['앞들림deg'] or p['앞발먼저deg'] or p['구름deg'] or p['앞속도'] or p['오른쪽속도'])}); return np.array(q, float).T
VF = lift14()
def fv(v): x, y = VF; return np.where(v < x[0], y[0]*np.maximum(v, .2)/x[0], np.interp(v, x, y))
def land(f, v14=False, kv=1., kmu=1., vmin=0.):
    d = pd.concat([pd.read_csv(IN[x]) for x in f.split('+')]); n0 = len(d); d = d[(d.foot_peak_N > 0) & (d.v_down >= vmin)]; v = d.v_down.values*kv; k = fv(np.full(len(v), 1.4))/fv(d.v_down.values) if v14 else fv(v)/fv(d.v_down.values); v = np.full(len(v), 1.4) if v14 else v; g = lambda *c: d[list(c)].values; I = []
    for ff, b in ((g('F_FR', 'F_FL', 'F_RR', 'F_RL'), g('Fx_body', 'Fy_body', 'Fz_body')), (g('f1_FR', 'f1_FL', 'f1_RR', 'f1_RL'), g('f1_Fx', 'f1_Fy', 'f1_Fz'))): n = np.maximum(np.abs(b[:, 2]), 1); I.append((np.maximum(ff, 0)*k[:, None], np.clip(-b[:, 0]/n, -1, 1)*kmu, np.clip(b[:, 1]/n, -1, 1)*kmu))
    return dict(v=v, I=I, tilt=np.maximum(np.abs(d.pitch_rel_deg.values), np.abs(d.roll_rel_deg.values)), 안닿음=n0-len(d), k=k)
def dafmax(t): a = np.max([tube('지금', w, t) for w in ('곧게', '옆', '앞', '뒤')], 0); b = np.max([SS[f'지금|{w}'][t]*gg('지금', w)*BT['총N'] for w in ('곧게', '옆', '앞', '뒤')], 0); return np.maximum(1, a/b)
DAF2 = dafmax(SPAR); BS = dict(np.load(IN['기저'])); CHK = J(IN['기저확인'])['확인']; FS, GS = J(IN['관절정적'])['정적'], J(IN['온기체'])['경우']; VOI = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
HOLD = [c4(d) for d in DIR]      # 기저에 안 쓴 경우 -> 모자란 만큼 곱함
def short(key): q = CHK[key]; t = max(q[c][1] for c in q); return max([1.]+[q[c][1]/max(q[c][0], 1e-6) for c in HOLD if q[c][1] > .3*t])
KB = {k: short(k) for k in CHK}
def kappa(m, mid=False):      # 푼 착지 경우의 응력 / 정적 관절 굽힘 (N m) 또는 / 정적 꼬리관 응력 (MPa) 의 최대
    if '허브' in m[0]: q = {c: max(FS[c].values()) for c in B if '끌림' in c or '곧게' in c or '마찰' in c}
    else: q = {c: GS[c]['관'][TAIL][0] for c in B if '끌림' in c or '곧게' in c or '마찰' in c}
    t = max(q.values()); w = [B[c][m]/v for c, v in q.items() if v > .25*t]; return float(np.median(w)) if mid else max(w)
PZ = {c: np.array(v) for c, v in J(IN['핀'])['핀z'].items()}
def pinbasis():      # 기저마다 [오른쪽, 왼쪽] 핀 힘 N/N
    a, b = PZ['한 발 3 g + 옆 끌림 0.4 + 짐']/(3*WP), PZ['참고 한 발 먼저 3.1 g 마찰 0.7 옆 + 짐']/(3.1*WP); q = .4*100.75/117.75; V1 = (.7*a-q*b)/(.7-q); V4 = PZ[ST]/N4; f = [V1, (PZ['참고 한 발 먼저 3.1 g 마찰 0.7 앞으로 + 짐']/(3.1*WP)-V1)/-.7, (b-V1)/.7, V4, (PZ[F7 % '뒤로']/N7-V4)/.7, (PZ[F7 % '앞으로']/N7-V4)/-.7, (PZ[F7 % '옆으로']/N7-V4)/.7]; return np.array(f+[x[::-1] for x in f[:3]], np.float32)
PB = pinbasis(); WR = {k: max(B[c]['날개 뿌리 (핀·껍질)', k]/abs(PZ[c][0]) for c in B if abs(PZ[c][0]) > 90 and '모터' not in c) for k in ('층 안', '층 사이')}; WB = {k: max(B[c]['날개 뿌리 휨 (스파 따라)', k]/GS[c]['관'][SPAR][0] for c in B if '끌림' in c or '곧게' in c or '마찰' in c) for k in ('층 안', '층 사이')}
TAILM = [m for m in MODES if m[0].startswith(('몸통 3', '몸통 4', 'V 꼬리')) or '허브' in m[0]]; KA = {m: kappa(m) for m in TAILM}; KM = {m: kappa(m, True) for m in TAILM}
def coef(f, qx, qy): a, b, r, D = f[:, 0], f[:, 1], (f[:, 2]+f[:, 3])/2, (f[:, 2]-f[:, 3])/2; return np.stack([a-r+D, qx*(a-r+D), qy*(a-r+D), 4*r, 4*r*np.maximum(qx, 0), 4*r*np.minimum(qx, 0), 4*r*qy, b-r-D, qx*(b-r-D), qy*(-b+r+D)], 1).astype(np.float32)
def comb(key, c):      # 착지마다 되살린 텐서의 최대 응력
    Z = BS[key]; n = BS.get(key+'|n'); out = np.empty(len(c), np.float32); ZZ = Z.transpose(1, 0, 2).reshape(10, -1); st = max(20, 600000//len(Z))
    for i in range(0, len(c), st):
        T = (c[i:i+st]@ZZ).reshape(-1, len(Z), 6)
        if n is None:
            if key.endswith('층 안'): out[i:i+st] = (np.abs((T[..., 1]+T[..., 2])/2)+np.hypot((T[..., 1]-T[..., 2])/2, T[..., 3])).max(1)
            else: x = T[..., 0]/2; out[i:i+st] = (x+np.sqrt(x*x+T[..., 4]**2+T[..., 5]**2)).max(1)
        else:
            t = [sum(T[..., k]*n[:, b if a == j else a] for k, (a, b) in enumerate(VOI) if j in (a, b)) for j in range(3)]; x = sum(t[j]*n[:, j] for j in range(3)); q = np.sqrt(np.maximum(sum(t[j]**2 for j in range(3))-x*x, 0)); out[i:i+st] = (x/2+np.hypot(x/2, q)).max(1)
    return out
def stress(L, opt='지금', mid=False):      # 추가 1 의 방법
    v = L['v']; o, fold, (jo, tl) = stress_old(L, opt, True); D = np.interp(v, V, DAF2)
    for j, m in enumerate(MODES):
        key = '|'.join(m); s = np.zeros(len(v))
        if key in KB or m[0] == '이음 2-3 맞춤 봉':
            for F, qx, qy in L['I']:
                G = F.copy(); G[:, 2:] = F[:, 2:].max(1)[:, None]
                for f in (F, G): c = coef(f, qx, qy); s = np.maximum(s, comb(key, c)*(1 if mid else KB[key]) if key in KB else np.abs(c@BS['맞춤 봉']).max(1)/(4*np.pi*float(BS['봉 길이'])))
            s = s*D*fine[m]
        if m[0].startswith('날개 뿌리 (핀'): s = np.maximum.reduce([np.abs(coef(F, qx, qy)@PB).max(1) for F, qx, qy in L['I']])*WR[m[1]]*(1 if mid else KSUP)*np.interp(v, V, DAF2 if mid else np.maximum(DAF2, np.maximum(dafmax('관절 앞'), dafmax('관절 뒤'))))
        if m[0].startswith('날개 뿌리 휨'): s = o[:, ALL.index((SPAR, '카본'))]*WB[m[1]]
        if m in KA: s = np.maximum(s, (KM if mid else KA)[m]*(jo if '허브' in m[0] else tl)*fine[m])
        if s.any(): o[:, j] = s
        else: o[:, j] *= D/np.interp(v, V, DAF[grp(m)])      # 볼록 한계 그대로 (날개 뿌리, 뚜껑), 흔들림 비만 바꿈
    return o, fold
def stress_old(L, opt='지금', extra=False):
    v = L['v']; o = np.zeros((len(v), len(ALL)), np.float32); D = {a: np.interp(v, V, q) for a, q in DAF.items()}; fold = np.zeros(len(v))
    TL = np.zeros(len(v))
    for F, qx, qy_ in L['I']:
        qy = np.abs(qy_); mn, mx = F.min(1), F.max(1); ex = F-mn[:, None]
        for j, m in enumerate(MODES): r0, sl, r1 = RT[m]; g = grp(m); r4 = r0+np.maximum(qx, 0)*sl[0]+np.maximum(-qx, 0)*sl[1]+qy*sl[2]; s = np.maximum(4*mn*r4+(ex[:, :2].sum(1)+ex[:, 2:].sum(1)*KR[g])*r1, 4*mx*r4)*D[g]*fine[m]*CB[m]*KSUP; o[:, j] = np.maximum(o[:, j], s)
        for j, m in enumerate(LG, len(MODES)): r0, a, b = LG[m]; f = F[:, :2].max(1) if '앞' in m[0] else F[:, 2:].max(1) if '뒤' in m[0] else mx; o[:, j] = np.maximum(o[:, j], f*(r0+np.abs(qx)*a+qy*b)*KSUP)
        def tb(t):
            ip = lambda w: np.interp(v, V, tube(opt, w, t))*np.maximum(v/V[-1], 1); s0 = ip('곧게'); base = np.maximum.reduce([ip(w) for w in ('곧게', '옆', '앞', '뒤')]); tl_ = np.maximum.reduce([ip(w) for w in ('옆 기울+5', '옆 기울-5', '앞, 뒤먼저5', '뒤, 앞먼저5')]); return s0+np.maximum(qx, 0)/.5*np.maximum(ip('뒤')-s0, 0)+np.maximum(-qx, 0)/.5*np.maximum(ip('앞')-s0, 0)+qy/.5*np.maximum(ip('옆')-s0, 0)+np.maximum(tl_-base, 0)*L['tilt']/5
        for j, t in enumerate(CT, len(MODES)+len(LG)): o[:, j] = np.maximum(o[:, j], tb(t))
        fold = np.maximum(fold, np.maximum(tb('관절 앞'), tb('관절 뒤'))/BT['관절_Nm_당_MPa']); TL = np.maximum(TL, tb(TAIL))
    return (o, fold, (fold, TL)) if extra else (o, fold)
ln = lambda c: np.sqrt(np.log(1+c*c)); CARB = {'정본': 300, '비관': 200, '낙관': 600}
MAT = {'층 안': 'inlayer_tension_MPa', '층 사이': 'interlayer_tension_MPa', '전단': 'interlayer_shear_MPa', '접착': 'epoxy_PLA_pull_off_MPa'}
def strength(n, corr='정본', carbon='정본', temp=1., shift=None, noscat=(), ten=False, seed=0):
    r = np.random.default_rng(rng0+seed); zb = {k: r.standard_normal(n) for k in ('층 안', '층 사이', '접착', '카본')}; za = r.standard_normal(n); o = np.empty((n, len(ALL)), np.float32)
    def x(k, zb_, zw):
        if k == '카본': md, cb, cw, tr = CARB[carbon], .2, .1, (100, 750)
        else: p = PR[MAT[k]]; md, cb, cw, tr = p['median'], p['cov_between_filament_printer'], p['cov_within_part'], p['truncate']
        k_ = '층 사이' if k == '전단' else k; s = 0 if k_ in noscat else 1; t = 1 if k == '카본' else temp; md = md*np.exp(-ln(cb)) if shift == k_ else md; return np.clip(md*np.exp(s*(ln(cb)*zb_+ln(cw)*zw)), *tr)*t
    for j, (_, k) in enumerate(ALL):
        a, w, w2 = (zb[k], r.standard_normal(n), r.standard_normal(n)) if corr == '정본' else (r.standard_normal(n),)*1+(r.standard_normal(n), r.standard_normal(n)) if corr == '독립' else (za, za, za); q = x(k, a, w)
        if k == '층 사이' and not ten: q = np.minimum(q, x('전단', a, w2))
        o[:, j] = q
    return o
def prob(S, Q, ci=True, boot=200):
    nL, n = len(S), len(Q); srt = np.sort(S, 0); pj = np.stack([1-np.searchsorted(srt[:, j], Q[:, j], 'right')/nL for j in range(S.shape[1])], 1); hit = np.where((pj > 0).any(1))[0]; pa = np.zeros(n); keep = hit if len(hit) <= 15000 else np.random.default_rng(1).choice(hit, 15000, False); ks = set(keep.tolist()); X = []; order = []
    for i in hit: js = np.where(pj[i] > 0)[0]; e = (S[:, js] > Q[i, js]).any(1); pa[i] = e.mean(); (X.append(e), order.append(i)) if i in ks else None
    f100 = lambda p: 1-(1-p)**100; o = dict(P1=float(pa.mean()), P100=float(f100(pa).mean()), 부서지는착지가있는기체=len(hit))
    if ci:
        if len(hit) == 0: o['95%'] = [0, 3/n]; o['P100_95%'] = [0, 3/n]
        else:
            r = np.random.default_rng(2); X = np.array(X, np.float32); w = r.multinomial(nL, np.full(nL, 1/nL), boot).astype(np.float32)/nL; q = np.clip(X@w.T, 0, 1); sc = len(hit)/len(keep)/n; b1, b2 = [], []
            for b in range(boot): i = r.poisson(1, len(q)); b1.append(float((q[:, b]*i).sum()*sc)); b2.append(float((f100(q[:, b])*i).sum()*sc))
            o['95%'] = np.percentile(b1, [2.5, 97.5]).tolist(); o['P100_95%'] = np.percentile(b2, [2.5, 97.5]).tolist()
        o['표본밖_착지_위쪽'] = 3/nL
    return o, dict(P1=pj.mean(0), P100=f100(pj).mean(0))
if __name__ == '__main__':
    O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=R, capture_output=True, text=True).stdout.strip(), 뜻=__doc__, 입력={k: hashlib.sha256(p.read_bytes()).hexdigest()[:12] for k, p in IN.items()}, 기체수=NA, 겹침오차_최대=sup, 겹침배수=KSUP, 흔들림={a: dict(zip(map(str, V), q.round(2))) for a, q in DAF.items()}, 흔들림_쓴값=dict(zip(map(str, V), DAF2.round(2))), 겹침모자람배수={k: round(v, 2) for k, v in KB.items()}, 비례계수={'|'.join(k): round(v, 3) for k, v in KA.items()}, 볼록확인={'|'.join(m): round(v, 2) for m, v in UND.items() if v > 1.05}, 잔칸비={'|'.join(m): round(v, 2) for m, v in fine.items() if v > 1}, 속도별힘=VF.tolist())
    LS = {'표본 착지': land('착지'), '거친 착지': land('거친'), '1.4 m/s (비율로 키움)': land('착지', v14=True), '1.4 m/s 참고 (0.7 m/s 이상만 키움)': land('착지+거친', v14=True, vmin=.7)}; Q = {k: strength(NA, **a) for k, a in {'정본': {}, '비관 카본': dict(carbon='비관'), '낙관 카본': dict(carbon='낙관'), '모두 독립': dict(corr='독립'), '모두 완전상관': dict(corr='상관')}.items()}; O['결과'] = {}
    for l, L in LS.items():
        o = O['결과'][l] = dict(착지수=len(L['v']), 안닿음=L['안닿음']); S, fold = stress(L); S2, fold2 = stress(L, '보강 +27 g')
        for k, q in Q.items(): o[k], pp = prob(S, q); (o.update(부품=sorted([dict(곳=m[0], 종류=m[1], P1=float(a), P100=float(b), 응력99=round(float(np.percentile(s, 99)), 2), 응력최대=round(float(s.max()), 2), 세기중앙=round(float(np.median(q[:, j])), 1), 잠정=bool(PROV(m))) for j, (m, a, b, s) in enumerate(zip(ALL, pp['P1'], pp['P100'], S.T))], key=lambda x: (-x['P1'], x['세기중앙']/max(x['응력최대'], .01)))) if k == '정본' else None)
        np_ = [j for j, m in enumerate(ALL) if not PROV(m)]; o['잠정 부품 뺀 전체'], _ = prob(S[:, np_], Q['정본'][:, np_]); o['스파 보강'] = {k: prob(S2, Q[k])[0] for k in ('정본', '비관 카본')}; js = ALL.index((SPAR, '카본')); o['스파만'] = {f'{n}|{k}': dict(zip(('P1', 'P100'), (float(x[0]) for x in prob(s[:, [js]], Q[k][:, [js]], False)[1].values()))) for n, s in (('지금', S), ('보강', S2)) for k in ('정본', '비관 카본', '낙관 카본')}; o['스파응력'] = {n: np.percentile(s[:, js], [50, 95, 99, 100]).round(1).tolist() for n, s in (('지금', S), ('보강', S2))}
        r = np.random.default_rng(3); mx = fold[r.integers(0, len(fold), (20000, 100))].max(1); bs = np.percentile(fold[r.integers(0, len(fold), (300, len(fold)))], [95, 99], axis=1); o['접이 이음 필요 굽힘 Nm'] = {'착지 1회 95/99/최대': [round(float(x), 1) for x in np.percentile(fold, [95, 99, 100])], '1회 99 % 의 95 % 구간': np.percentile(bs[1], [2.5, 97.5]).round(1).tolist(), '100회 중 최대 95/99': np.percentile(mx, [95, 99]).round(1).tolist()}
        o['첫 방법 (못 씀)'] = prob(stress_old(L)[0], Q['정본'][:5000], False)[0]; se = {}; q0 = Q['정본'][:NS]; 
        def sens(k, s, q): p = prob(s, q, False)[0]; se[k] = dict(P1=p['P1'], P100=p['P100'])
        sens('기준 (뽑기 30000)', S, q0)
        for k in ('층 안', '층 사이', '접착', '카본'): sens(f'{k} 중앙값 -1 시그마', S, strength(NS, shift=k)); sens(f'{k} 흩어짐 없앰', S, strength(NS, noscat=(k,)))
        sens('응력 x 1.3', S*1.3, q0); sens('응력 x 0.8', S*.8, q0); sens('40 도', S, strength(NS, temp=.68)); sens('50 도', S, strength(NS, temp=.14)); sens('층 사이 = 당김 세기만', S, strength(NS, ten=True))
        Sm = stress(L, mid=True)[0]; qt = strength(NS, ten=True); sens('덜 나쁜 쪽 모음 (가운데 비례계수·배수 없음, 층 사이 = 당김 세기)', Sm, qt); sens('덜 나쁜 쪽 응력만', Sm, q0)
        def need(s, q, key):      # 전체 확률이 1 % 가 되는 응력 배수
            a, b = .1, 2.
            for _ in range(9): c = (a+b)/2; a, b = (c, b) if prob(s*c, q[:5000], False)[0][key] < .01 else (a, c)
            return round(a, 2)
        o['1 % 가 되는 응력 배수'] = {'P1': need(S, q0, 'P1'), 'P100': need(S, q0, 'P100'), 'P1 덜 나쁜 쪽': need(Sm, qt, 'P1')}
        if '1.4' not in l: f = '착지' if '표본' in l else '거친'; sens('내려오는 속도 x 1.2', stress(land(f, kv=1.2))[0], q0)
        sens('마찰 x 1.4', stress(land('착지+거친' if '참고' in l else '거친' if '거친' in l else '착지', v14='1.4' in l, kmu=1.4, vmin=.7 if '참고' in l else 0.))[0], q0); o['민감도'] = dict(sorted(se.items(), key=lambda t: -t[1]['P1'])); print(l, round(time.time()-T0), '초', flush=True)
        json.dump(O, open(H/'s7.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x))
    e = lambda x: f'{x:.2g}'
    print({k: O[k] for k in ('겹침배수', '흔들림_쓴값', '겹침모자람배수', '비례계수', '속도별힘')})
    for l, o in O['결과'].items():
        print('\n==', l, o['착지수'])
        for k in [*Q, '잠정 부품 뺀 전체', '첫 방법 (못 씀)']: print(k, {a: ([e(i) for i in b] if isinstance(b, list) else e(b)) for a, b in o[k].items()})
        for p in o['부품'][:14]: print('  ', p['곳'], p['종류'], e(p['P1']), e(p['P100']), p['응력99'], p['응력최대'], p['세기중앙'], '잠정' if p['잠정'] else '')
        print('보강', {k: (e(b['P1']), e(b['P100'])) for k, b in o['스파 보강'].items()}, {k: (e(b['P1']), e(b['P100'])) for k, b in o['스파만'].items()}, o['스파응력']); print('접이', o['접이 이음 필요 굽힘 Nm'], o['1 % 가 되는 응력 배수']); print('민감도', {k: (e(b['P1']), e(b['P100'])) for k, b in o['민감도'].items()})
