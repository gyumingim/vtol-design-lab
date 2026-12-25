"""12-25 행정을 바꾼 다리로 2 m/s 착지를 휘는 기체로 (fea_global.drop_sus) 풀어, 접이 관절·가운데 스파·몸통 단면 휨이 정적 15.6 g 의 몇 배인지 = 부품이 느끼는 '같은 정적 g'. python tools/leg_stroke_flex.py [결과 json]. 계산값. 12-25 고침: 이름 = 발 마찰 힘이 향하는 쪽 (예전 결과는 미끄러지는 쪽 이름이라 정적 끌림과 짝이 반대였음)."""
import sys, json, math, datetime, numpy as np, fea_global as F, fea_core as C, leg_stroke as LS, legs2 as L
f, _ = F.model(); M = F.masses(f); M = M+[(('f', min((k[1] for k in f.key if k[0] == 'f'), key=lambda x: abs(x-202.5))), (202.5, 0, -22.), C.PAY)]; Z = F.pipe(25, 23)['I']/12.5
el0 = list(f.el); f.el = [(a, b, q, m, '관절 '+('앞' if f.X[a][0] < 207 else '뒤') if nm == '붐관 Ø25/23 바깥쪽' and min(abs(f.X[a][0]-1.25), abs(f.X[a][0]-416.75)) < .01 else nm) for a, b, q, m, nm in f.el]
inv = {i: k for k, i in f.key.items()}; BD = [j for j, (a, b, q, m, nm) in enumerate(f.el) if inv.get(a, ('',))[0] == 'f' and inv.get(b, ('',))[0] == 'f']; print('몸통 요소', len(BD))
def bend(hist):
    V = hist[0]; mx = np.zeros(len(BD))
    for h in hist[1:][::3]:
        E = f.forces(V@h[1]); mx = np.maximum(mx, [math.hypot(E[j][0][4], E[j][0][5]) for j in BD])
    return mx/1e3
O, _i = F.cases(f, M[:-1]); ST = {}
for k, c in O.items():
    if '15.6' in k and '짐' in k: ST[k] = dict(앞=max(float((m[1]**2+m[2]**2)**.5)/1e3 for (a, b), (_, m) in c.link.items() if a[0] == 'b' and b[0] == 'b' and a[2] < 207), 뒤=max(float((m[1]**2+m[2]**2)**.5)/1e3 for (a, b), (_, m) in c.link.items() if a[0] == 'b' and b[0] == 'b' and a[2] >= 207), 몸통=max(math.hypot(e[4], e[5])/1e3 for j in BD for e in c.E[j]))
print('정적', {k: {a: round(b, 1) for a, b in v.items()} for k, v in ST.items()}); R = {'정적 15.6': ST}
DS = (('곧게', None, 0., '네 발 15.6 g 곧게 + 짐'), ('발 마찰 앞쪽 0.4', (3., 0), .4, '네 발 15.6 g + 앞으로 끌림 0.4 + 짐'), ('발 마찰 뒤쪽 0.4', (-3., 0), .4, '네 발 15.6 g + 뒤로 끌림 0.4 + 짐'), ('옆 0.4', (0, 3.), .4, '네 발 15.6 g + 옆 끌림 0.4 + 짐'))
Z0 = F.ZG
for nm, S, F0, F1, v in (('지금 5 km/h', 25., 57.8, 148., 1.39), ('지금 7.2', 25., 57.8, 148., 2.), ('두 개 40', 40., 76., 148.2, 2.), ('두 개 50', 50., 57.9, 148.2, 2.), ('두 개 60', 60., 39.9, 148.2, 2.), ('두 개 50, 5 km/h', 50., 57.9, 148.2, 1.39)):
    F.ZG = Z0-(S-25)
    for dn, sv, mu, sk in DS:
        h = []; q = F.drop_sus(f, M, v, (*LS.curve(S, F0, F1, mu, .2, 8.), 1.), T=.16, slide=sv, mu=mu, hist=h); jm = {a: q['관']['관절 '+a][0]*Z/1e3 for a in ('앞', '뒤')}; bm = float(bend(h).max()); s = ST[sk]
        R[f'{nm} {dn}'] = r = dict(땅g=q['땅반력_최대_g'], 눌림=q['눌림mm'], 다눌림=q['다눌림'], 스파안전율=q['스파안전율'], 튐=q['튐mm'], 관절Nm={a: round(b, 1) for a, b in jm.items()}, 몸통Nm=round(bm, 1), 같은정적g=dict(앞관절=round(15.6*jm['앞']/s['앞'], 1), 뒤관절=round(15.6*jm['뒤']/s['뒤'], 1), 몸통=round(15.6*bm/s['몸통'], 1) if s['몸통'] else None)); print(nm, dn, r, flush=True)
if len(sys.argv) > 1: json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 경우=R)), open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
