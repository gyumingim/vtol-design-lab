"""S7 추가 5: 새 형상, 표본 착지를 몸통 FEA 로 직접 푼 값에 맞춘 식. FEA_WORK=<얼린 폴더> python study_s7/s7c.py <A 폴더> <B 폴더> [몸통 표본 키] -> study_s7/s7c.json"""
import sys, json, datetime, pathlib, subprocess; H = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(H), str(H.parent/'tools')]
import numpy as np, math; from scipy.optimize import nnls; import s7, dyn_all as DA, fea_global as F, legs2 as L
R = H.parent; J = lambda f: json.load(open(R/'results_2m'/f, encoding='utf8')); FB, FL, SM = J('fea_body.json'), J('fea_local.json'), J('snap_samples.json')['경우']; PRE = '칸 3.0 mm 고침: '; KS = PRE+(sys.argv[3] if len(sys.argv) > 3 else '고른안_표본'); ST = PRE+'고른안_정적'
C = {n: i+2 for i, n in enumerate(DA.NM)}; Z = {w: {k: np.load(pathlib.Path(d)/f'dynb_{k}.npy') for k in 'nv'} for w, d in zip('AB', sys.argv[1:3])}; TB = {k: DA.table(k) for k in 'nv'}; MU = {k: dict(zip(t.i.astype(int), t.mu)) for k, t in TB.items()}
def flat(x):
    o = {(a, k): b[k]['MPa'] for a, b in x['부위'].items() for k in ('층 안', '층 사이') if k in b}; o.update({('뒤 뚜껑', k): x['뚜껑'][k]['MPa'] for k in ('층 안', '층 사이') if k in x.get('뚜껑', {})})
    for j, n in (('이음12_접착', '이음 1-2 접착'), ('이음23_접착', '이음 2-3 접착')): o.update({(f'{n} {s}', '접착'): x[j][s]['MPa'] for s in ('맞댄 면', '고리 면')})
    return o
# 잔 칸 / 3 mm 비 (같은 정적 경우)
SUB = {**s7.SUBMAP, '옆벽 (뿌리 판·클램프 받침)': ['클램프·핀 자리'], '뒤 뚜껑 구멍 앞 모서리': ['클램프·핀 자리']}; fine = {}
for s, cs in FB[ST]['부분확대'].items():
    for c, hs in cs.items():
        a = flat(FB[ST]['경우'][c]); v = hs[min(hs, key=lambda q: float(q.split()[1]))]
        for t in SUB.get(s, []):
            for k in ('층 안', '층 사이'): fine[t, k] = max(fine.get((t, k), 1.), v[k]['MPa']/max(a[t, k], 1.5))
        for j, n in (('이음12_접착', '이음 1-2 접착'), ('이음23_접착', '이음 2-3 접착')):
            for q in ('맞댄 면', '고리 면'):
                if j in v and q in v[j]: fine[f'{n} {q}', '접착'] = max(fine.get((f'{n} {q}', '접착'), 1.), v[j][q]['MPa']/max(a[f'{n} {q}', '접착'], .4))
# 직접 푼 표본: 착지마다 순간들의 최대
ROW = []
for n0, r in SM.items():
    q = [flat(x) for c, x in FB[KS]['경우'].items() if c.startswith(n0+' @')]
    if q and r['착지']['묶음'] in 'nv': k, i = r['착지']['묶음'], r['착지']['i']; ROW.append((n0, k, i, Z['A'][k][Z['A'][k][:, 1] == i][0], {m: max(x[m] for x in q) for m in q[0]}))
assert len(ROW) >= 15, len(ROW); BM = list(ROW[0][4]); mm = lambda z, p: np.max([z[..., C[f'{p}{x:.0f}']] for x in DA.SX], 0)
SEC = {'코 나사': (-29, 80), '배터리': (21, 201), '몸통 1-2': (61, 151), '이음 1-2': (61, 151), '앞 다리': (80, 201), '스파 통': (151, 267), '클램프': (201, 311.6), '뒤 다리': (236, 311.6), '몸통 2-3': (267, 361), '이음 2-3': (267, 361), '몸통 3': (311.6, 421), '몸통 4': (421, 421), '뒤 뚜껑': (201, 361)}
def feat(z, m): a, b = next(v for s, v in SEC.items() if m[0].startswith(s)); X = [x for x in DA.SX if a <= x <= b]; return np.stack([np.max([z[..., C[f'{p}{x:.0f}']] for x in X], 0) for p in 'MT']+[z[..., C['발']]], -1)
def fit(m):
    X, y = np.array([feat(r[3], m) for r in ROW], float), np.array([max(r[4][m], .05) for r in ROW]); f = lambda I: nnls(X[I]/y[I, None], np.ones(len(I)))[0]; A = np.arange(len(y)); lo = np.array([math.log(y[i]/max(X[i]@f(A[A != i]), 1e-6)) for i in A]); return f(A), float(np.exp(lo.mean())), float(lo.std(ddof=1)), lo
FIT = {m: fit(m) for m in BM}; EPS = np.random.default_rng(7).standard_normal(20000)
# 다른 부품: FEA MPa / 같은 정적 경우의 보 모델 값
f, _ = F.model(); CS, _ = F.cases(f, F.masses(f)); key = {i: q for q, i in f.key.items()}; HU = [i for i, (a, *_, nm) in enumerate(f.el) if nm == '붐관 Ø25/23 안쪽' and key[a][2] in (131, 315)]; PN = [(a, b, q) for a, b, q in f.sp if key[a] == ('f', 266)]
def met(c):
    pin = [abs(q[2]*(c.u[6*b:6*b+3]-c.u[6*a:6*a+3]-np.cross(c.u[6*a+3:6*a+6], f.X[b]-f.X[a]))[2]) for a, b, q in PN]; s = c.stress(); return {'허브': max(math.hypot(*c.E[i][0][4:6])/1e3 for i in HU), '스파': next(v[0] for n, v in s.items() if n.startswith('안쪽 스파')), '꼬리관': next(v[0] for n, v in s.items() if n.startswith('꼬리관')), '핀': max(pin)}
MT = {c: met(q) for c, q in CS.items()}; land = lambda c: '발' in c or '마찰' in c; OT = {}
def last(n): d = FL.get(n+' (출력껍질)', FL[n]); return d[min(d, key=lambda s: float(s.split()[1]))]['경우']
for nm, by in (('붐 허브', '허브'), ('V 꼬리 가운데 블록', '꼬리관'), ('날개 뿌리 (핀·껍질)', '핀'), ('날개 뿌리 휨 (스파 따라)', '스파')):
    for k in ('층 안', '층 사이'): q = {c: (x[k]['MPa'], MT[c][by]) for c, x in last(nm).items() if c in MT and land(c) and k in x}; t = max(b for _, b in q.values()); OT[nm, k] = (by, max(a/b for a, b in q.values() if b > .3*t))
def legrate(cs, nm):
    for k in ('층 안', '층 사이'):
        g = {}
        for c, x in cs.items(): c = c.split(': ', 1)[-1].replace(' (반대쪽 발)', ''); g[c] = max(g.get(c, 0), x[k]['MPa'])
        r = []      # (발 힘 N, 마찰, MPa)
        for c, v in g.items():
            if c in s7.ONE: r.append((s7.ONE[c], .7 if '0.7' in c else .4, v))
            elif '10.6 g' in c: r.append((s7.N7/4, .7, v))
            elif '15.6 g' in c and '짐' in c: r.append((s7.N4/4, 0. if '곧게' in c else .4, v))
        r0 = max([v/n for n, mu, v in r if mu == 0] or [0]); OT[nm, k] = ('발', r0, max(max(0, (v/n-r0)/mu) for n, mu, v in r if mu))
legrate({c: x for c, x in last('다리 틀 07·08').items() if '받침' in c}, '다리 받침 07'); legrate(last('다리 모서리 08 잔 칸'), '다리 모서리 08')
CB = [('안쪽 스파 (카본)', '스파'), ('바깥 스파 (카본)', '바깥 스파'), ('꼬리관 (카본)', '꼬리관'), ('V 판 관 (카본)', 'V 관')]; ALL = BM+list(OT)+[(a, '카본') for a, _ in CB]
def stress(w, k, wc=False):
    z = Z[w][k].astype(float); o = np.empty((len(z), len(ALL)), np.float32); mu = np.array([MU[k][int(i)] for i in z[:, 1]]); e = EPS[:len(z)]
    for j, m in enumerate(ALL):
        if m in FIT: c, b, s, _ = FIT[m]; o[:, j] = feat(z, m)@c*b*np.exp(s*e)*fine.get(m, 1.)      # 남는 흩어짐: 모든 곳에 같은 난수
        elif m in OT: q = OT[m]; o[:, j] = z[:, C[q[0]]]*(q[1] if len(q) == 2 else q[1]+mu*q[2])
        else: o[:, j] = z[:, C[dict(CB)[m[0]]]]
    return o
SHEAR = {m for m in OT if m[1] == '층 사이'}; PR = s7.PR
def strength(n, inter='가', glue='가', seed=0, temp=1.):
    r = np.random.default_rng(20261225+seed); zb = {k: r.standard_normal(n) for k in ('층 안', '층 사이', '접착', '카본')}; o = np.empty((n, len(ALL)), np.float32)
    for j, m in enumerate(ALL):
        k = m[1]; p = {'층 안': PR['inlayer_tension_MPa'], '층 사이': PR['interlayer_shear_MPa' if m in SHEAR else 'interlayer_tension_MPa'], '접착': PR['epoxy_PLA_pull_off_MPa']}.get(k); md, cb, cw, tr = (300, .2, .1, (100, 750)) if p is None else (p['median'], p['cov_between_filament_printer'], p['cov_within_part'], p['truncate'])
        if k == '층 사이' and inter != '가': md, cb = inter*(16/22 if m in SHEAR else 1), 0.
        if k == '접착' and glue != '가': md, cb = glue, 0.
        o[:, j] = np.clip(md*np.exp(s7.ln(cb)*zb[k]+s7.ln(cw)*r.standard_normal(n)), *tr)*(1 if k == '카본' else temp)
    return o
def run(S, Q, boot=200): o, pp = s7.prob(S, Q, True, boot); top = sorted(zip(ALL, pp['P1'].tolist(), pp['P100'].tolist(), S.T, np.median(Q, 0)), key=lambda t: (-t[1], t[4]/max(t[3].max(), .01)))[:14]; return dict(o, 부품=[dict(곳=m[0], 종류=m[1], P1=a, P100=b, 응력50_99_최대=np.percentile(s, [50, 99, 100]).round(1).tolist(), 세기중앙=round(float(q), 1)) for m, a, b, s, q in top])
def need(S, Q, t=.01):      # P1 = 1 % 가 되는 응력 배수
    a, b = .05, 4.
    for _ in range(9): c = math.sqrt(a*b); a, b = (c, b) if s7.prob(S*c, Q[:8000], False)[0]['P1'] < t else (a, c)
    return round(a, 2)
if __name__ == '__main__':
    O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=R, capture_output=True, text=True).stdout.strip(), 뜻=__doc__, 표본키=KS, 직접푼착지=len(ROW), 잔칸비={'|'.join(m): round(v, 2) for m, v in fine.items() if v > 1}, 식={'|'.join(m): dict(휨=round(c[0], 4), 비틀림=round(c[1], 4), 발=round(c[2], 5), 치우침=round(b, 2), 흩어짐=round(s, 2)) for m, (c, b, s, _) in FIT.items()}, 다른부품={'|'.join(m): q for m, q in OT.items()}, 결과={}); N = 100000
    QS = {'가 저장소 가정': strength(N), '나 시편 합격선 20': strength(N, 20.), '나 + 접착 합격선 5': strength(N, 20., 5.)}; NM = {'n': '표본 착지', 'v': '1.4 m/s (비율로 키움, 앞 3000)'}
    for w in 'AB':
        for k in 'nv':
            S = stress(w, k)
            for q, Q in QS.items():
                o = O['결과'][f'무게 {w} | {NM[k]} | {q}'] = run(S, Q); o['1 % 가 되는 응력 배수'] = need(S, Q); print(f'\n== 무게 {w} | {NM[k]} | {q}: P1 {o["P1"]:.3g} {["%.2g" % x for x in o["95%"]]} P100 {o["P100"]:.3g}, 1 % 배수 {o["1 % 가 되는 응력 배수"]}')
                if w == 'A': [print('  ', x['곳'], x['종류'], f'{x["P1"]:.2g}', x['응력50_99_최대'], x['세기중앙']) for x in o['부품'][:9]]
    json.dump(O, open(H/'s7c.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
