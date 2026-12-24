"""S7 고친 계산 (PREREG_S7.md 추가 2). python study_s7/s7b.py -> study_s7/s7b.json. 앞에 dyn_all.py 가 필요. 원래 결과 s7.json 은 안 건드림."""
import sys, json, datetime, pathlib, subprocess, time; H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); sys.path.insert(0, str(H.parent/'tools')); import numpy as np, pandas as pd, s7, fea_global as F, dyn_all as DA
RHO = 22/16; T0 = time.time(); Z = np.load(H/'dyn_all.npz'); COL = {n: i for i, n in enumerate(Z['이름'])}
# 단면 휨의 정적 기저 (My, Mz)
f, _ = F.model(); CS, _ = F.cases(f, F.masses(f)); fe = [(i, f.X[a][0], f.X[b][0]) for i, (a, b, *_, nm) in enumerate(f.el) if nm == '몸통 껍질']; SX = DA.SX
def sec(E): o = []; [o.append([((E[i][0][q])*(1-t)+E[i][1][q]*t)/1e3 for q in (4, 5, 3)]) for x in SX for i, t in [next((i, (x-a)/(b-a)) for i, a, b in fe if a <= x < b)]]; return np.array(o)
MS = {c: sec(q.E) for c, q in CS.items()}; WP, WN, N4, N7 = s7.WP, s7.WN, s7.N4, s7.N7
def basis():
    a, b = MS['한 발 3 g + 옆 끌림 0.4 + 짐']/(3*WP), MS['참고 한 발 먼저 3.1 g 마찰 0.7 옆 + 짐']/(3.1*WP); q = .4*100.75/117.75; V1 = (.7*a-q*b)/(.7-q); V4 = MS[s7.ST]/N4; g = lambda d: MS[s7.F7 % d]/N7; o = [V1, (MS['참고 한 발 먼저 3.1 g 마찰 0.7 앞으로 + 짐']/(3.1*WP)-V1)/-.7, (b-V1)/.7, V4, (g('뒤로')-V4)/.7, (g('앞으로')-V4)/-.7, (g('옆으로')-V4)/.7]; return np.array(o+[x*[1, -1, -1] for x in o[:3]])
MB = basis(); SEC = {'코 나사': [0, 1], '배터리': [1, 2, 3, 4], '몸통 1-2': [3], '이음 1-2': [3], '앞 다리': [3, 4], '스파 통': [4, 5, 6], '클램프': [6, 7], '뒤 다리': [7], '몸통 2-3': [8], '이음 2-3': [8], '몸통 4': [10]}
_sn = json.load(open(H.parent/'results_2m/snap_land.json', encoding='utf8'))['경우']; _fb = json.load(open(s7.IN['몸통'], encoding='utf8')); SNB = {}
for c, x in _fb['칸 3.0 mm 고침: 카본다리'+(s7.GEO or '_순간')]['경우'].items():      # 순간 하중으로 푼 몸통 (진동 관성이 들어 있음)
    if '순간' in c: n0, xs = c.rsplit(' @x', 1); q = _sn[n0]['단면휨Nm']; r = q[min(q, key=lambda t: abs(float(t)-float(xs)))]; SNB[c] = (s7.flat(x), list(r['모든단면'].values()), list(r['비틀림'].values()))
def kap(m, js):      # 응력 <= kM 휨 + kT 비틀림 (MPa / N m). 순간 하중으로 푼 모든 경우를 덮는 가장 작은 두 계수
    from scipy.optimize import linprog; A = np.array([[max(q[j] for j in js), max(t[j] for j in js)] for _, q, t in SNB.values()]); b = np.array([x[m] for x, *_ in SNB.values()]); w = b > .3*b.max(); r = linprog(A[w].sum(0), -A[w], -b[w], bounds=[(0, None), (0, None if A[:, 1].max() > 2 else 0)]); return [float(x) for x in r.x]
KM = {m: (next(j for s, j in SEC.items() if m[0].startswith(s)), ) for m in s7.MODES if any(m[0].startswith(s) for s in SEC)}; KM = {m: (j, kap(m, j)) for m, (j,) in KM.items()}
CHK3 = {c: [round(float(max(.24*MS[c][9][0], -.29*MS[c][9][0])+.21*abs(MS[c][9][1])), 2), s7.B[c]['몸통 3', '층 사이']] for c in s7.B if '발' in c and '한 발' not in c or '마찰' in c and '한 발' not in c}; K3 = max(([] if s7.GEO else [1.])+[b/a for a, b in CHK3.values()])
HUB = json.load(open(H/'hub_rate.json', encoding='utf8')) if s7.GEO else {'층 사이': 14.1/26.1, '층 안': 45/5.66/26.1, '전단몫': RHO, '출처': '검사자 칸 1.5 mm, 앞으로 0.4 정적 (고치기 전 허브)'}
def comb_eq(key, c):      # 층 사이: 당김과 전단을 나눠 당김 세기와 견줄 값으로
    Zk = s7.BS[key]; ZZ = Zk.transpose(1, 0, 2).reshape(10, -1); out = np.empty(len(c), np.float32); st = max(20, 600000//len(Zk))
    for i in range(0, len(c), st): T = (c[i:i+st]@ZZ).reshape(-1, len(Zk), 6); out[i:i+st] = np.sqrt((np.maximum(T[..., 0], 0)**2+RHO**2*(T[..., 4]**2+T[..., 5]**2)).max(1))
    return out
def daf_fix():      # 오류 2 고침: 정적 끌림 50 N
    st = {}
    for w, sv in (('곧게', None), ('옆', (0, 1)), ('앞', (1, 0)), ('뒤', (-1, 0))):      # 앞으로 감 = 뒤로 끄는 힘
        c = F.Case(f, F.masses(f)); [c.add(('f', F.XF[i]), (F.LEG[i][0], s*121.5, F.ZG), (*([50.*a for a in sv] if sv else (0, 0)), 100.)) for i in (0, 1) for s in (1, -1)]; st[w] = c.run().stress()[s7.SPAR][0]/400
    a = np.max([s7.tube('지금', w, s7.SPAR) for w in st], 0); b = np.max([st[w]*s7.gg('지금', w)*s7.BT['총N'] for w in st], 0); return np.maximum(1, a/b)
DAFS = daf_fix()
def stress(L, dyn):
    v = L['v']; o, _ = s7.stress_old(L); g = lambda n: dyn[:, COL[n]].astype(float); D = np.interp(v, s7.V, DAFS); assert len(dyn) == len(v)
    for j, m in enumerate(s7.ALL):
        key = '|'.join(m); lay = m[1] == '층 사이'
        if key in s7.KB or m[0] == '이음 2-3 맞춤 봉':
            s = np.zeros(len(v)); mq = np.zeros(len(v)); tq = np.zeros(len(v))
            for P, x, y in L['I']:
                G = P.copy(); G[:, 2:] = P[:, 2:].max(1)[:, None]; B_ = [s7.coef(P, x, y)@MB[:, q] for q in KM[m][0]] if m in KM else []; mq = np.maximum(mq, np.max([np.hypot(b[:, 0], b[:, 1]) for b in B_], 0)) if B_ else mq; tq = np.maximum(tq, np.max([abs(b[:, 2]) for b in B_], 0)) if B_ else tq
                for f_ in (P, G): c = s7.coef(f_, x, y); s = np.maximum(s, (comb_eq(key, c) if lay else s7.comb(key, c))*s7.KB[key] if key in s7.KB else np.abs(c@s7.BS['맞춤 봉']).max(1)/(4*np.pi*float(s7.BS['봉 길이'])))
            if m in KM: q, k = KM[m]; md = np.max([g(f'M{SX[i]:.0f}') for i in q], 0); tm = np.max([g(f'T{SX[i]:.0f}') for i in q], 0); s = s*(1 if m[0] == '몸통 3' else D)+k[0]*np.maximum(md-mq*D, 0)+k[1]*np.maximum(tm-tq*D, 0)
            if m[0] == '몸통 3': s = np.maximum(s, K3*g('c3')*(1 if lay else 7/11))
            o[:, j] = s*s7.fine[m]
        elif m[0] == '붐 허브': o[:, j] = g('허브')*HUB[m[1]]*(HUB['전단몫'] if lay else 1)
        elif m[0].startswith('날개 뿌리 (핀'): o[:, j] = g('핀')*s7.WR[m[1]]*(RHO if lay else 1)
        elif m[0].startswith('날개 뿌리 휨'): o[:, j] = g('스파')*s7.WB[m[1]]
        elif m[0].startswith('V 꼬리'): o[:, j] = g('꼬리관')*s7.KA[m]*(RHO if lay else 1)
        elif m[0] == '뒤 뚜껑': o[:, j] *= D/np.interp(v, s7.V, s7.DAF['스파'])*(RHO if lay else 1)
        elif m in s7.LG and lay: o[:, j] *= RHO
        elif m[1] == '카본' and m[0] in (s7.SPAR, '바깥 스파 Ø14/12', s7.TAIL, 'V 판 관 Ø10/8'): o[:, j] = g({s7.SPAR: '스파', s7.TAIL: '꼬리관', 'V 판 관 Ø10/8': 'V 관'}.get(m[0], '바깥 스파'))
    return o
def pick(L, k, src, ids):      # dyn 표에서 같은 착지 찾기
    d = {(int(a), int(b)): i for i, (a, b) in enumerate(Z[k][:, :2])}; keep = np.array([i for i, q in enumerate(zip(src, ids)) if q in d]); return dict(v=L['v'][keep], I=[(a[keep], b[keep], c[keep]) for a, b, c in L['I']], tilt=L['tilt'][keep], k=L['k'][keep], 안닿음=L['안닿음']), Z[k][[d[src[i], ids[i]] for i in keep]]
if __name__ == '__main__':
    O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=H.parent, capture_output=True, text=True).stdout.strip(), 뜻=__doc__, 몸통3_단면식_확인=CHK3, 몸통3_배수=K3, 흔들림=DAFS.round(2).tolist(), 허브=HUB, 단면계수={'|'.join(m): [round(x, 3) for x in k] for m, (_, k) in KM.items()}, 입력={k: s7.hashlib.sha256(p.read_bytes()).hexdigest()[:12] for k, p in s7.IN.items()}, 결과={}); print(CHK3, K3, DAFS)
    NA = s7.NA; Q = s7.strength(NA, ten=True); QS = {'모두 독립': s7.strength(NA, corr='독립', ten=True), '모두 완전상관': s7.strength(NA, corr='상관', ten=True)}
    for l, k, a in (('표본 착지', 'n', dict(f='착지')), ('거친 착지', 'r', dict(f='거친')), ('1.4 m/s (비율로 키움, 앞 3000)', 'v', dict(f='착지', v14=True)), ('1.4 m/s 참고 (0.7 m/s 이상만)', 'w', dict(f='착지+거친', v14=True, vmin=.7))):
        d = pd.concat([pd.read_csv(s7.IN[x]).assign(src=i) for x, i in (('착지', 0), ('거친', 1)) if x in a['f']]); d = d[(d.foot_peak_N > 0) & (d.v_down >= a.get('vmin', 0))]; ids, src = d.i.astype(int).tolist(), d.src.tolist(); L, dyn = pick(s7.land(**a), k, src, ids); S = stress(L, dyn); o = O['결과'][l] = dict(착지수=len(S)); o['정본'], pp = s7.prob(S, Q)
        for q, R in QS.items(): o[q] = s7.prob(S, R)[0]
        o['부품'] = sorted([dict(곳=m[0], 종류=m[1], P1=float(x), P100=float(y), 응력50_99_최대=np.percentile(s, [50, 99, 100]).round(1).tolist(), 세기중앙=round(float(np.median(Q[:, j])), 1)) for j, (m, x, y, s) in enumerate(zip(s7.ALL, pp['P1'], pp['P100'], S.T))], key=lambda x: (-x['P1'], x['세기중앙']/max(x['응력50_99_최대'][2], .01)))
        p = s7.PR['interlayer_tension_MPa']; md, cb = p['median'], p['cov_between_filament_printer']; o['층 사이 중앙값을 안다면 (부품 안 흩어짐만)'] = {}
        for x in (30, 22, 20, 16, 11.5): p['median'], p['cov_between_filament_printer'] = x, 0.; r = s7.prob(S, s7.strength(30000, ten=True), False)[0]; o['층 사이 중앙값을 안다면 (부품 안 흩어짐만)'][str(x)] = [r['P1'], r['P100']]
        p['median'], p['cov_between_filament_printer'] = md, cb; Q3 = Q[:30000]; o['민감도'] = {n: list(s7.prob(s, q, False)[0].values())[:2] for n, s, q in (('응력 x 1.3', S*1.3, Q3), ('40 도', S, s7.strength(30000, ten=True, temp=.68)), ('50 도', S, s7.strength(30000, ten=True, temp=.14)), ('층 사이 중앙값 -1 시그마', S, s7.strength(30000, ten=True, shift='층 사이')), ('비관 카본', S, s7.strength(30000, ten=True, carbon='비관')), ('전단 규칙 옛것 (작은 쪽)', S, s7.strength(30000)))}; o['관절 굽힘 Nm 95/99/최대'] = np.percentile(dyn[:, COL['관절']], [95, 99, 100]).round(1).tolist(); o['허브 굽힘 Nm 50/99/최대'] = np.percentile(dyn[:, COL['허브']], [50, 99, 100]).round(1).tolist()
        e = lambda x: f'{x:.2g}'; print('\n==', l, len(S), round(time.time()-T0), '초'); [print(q, {a: ([e(i) for i in b] if isinstance(b, list) else e(b)) for a, b in o[q].items()}) for q in ('정본', *QS)]; [print('  ', x['곳'], x['종류'], e(x['P1']), e(x['P100']), x['응력50_99_최대'], x['세기중앙']) for x in o['부품'][:12]]; print({k: [e(i) for i in v] for q in ('층 사이 중앙값을 안다면 (부품 안 흩어짐만)', '민감도') for k, v in o[q].items()}, o['관절 굽힘 Nm 95/99/최대'], o['허브 굽힘 Nm 50/99/최대'], flush=True)
    json.dump(O, open(H/f's7b{s7.GEO}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
