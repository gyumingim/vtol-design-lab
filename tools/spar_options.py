"""가운데 스파 보강안 비교 (보 모델, 시간에 따라 푼 착지 + 정적 15.6 g). python tools/spar_options.py -> results_2m/spar_options.json
fea_global.drop_sus 를 그대로 씀. 관마다·구간마다 (안쪽 관 있는 곳 / 속관만 / 맨 관) 가장 큰 응력을 따로 재서 약한 자리가 관 끝으로 옮겨가는지 봄. 카본 200 MPa·E 70 GPa·비중 1.6 은 가정. 한 겹마다 굽힘을 단단함 비율로 나눠 가진다고 봄 (접착은 굽힘을 넘기는 데만).
기준 = 5 km/h, 옆 3 m/s 로 미끄러짐 마찰 0.7, 5도 기울기 포함, 짐 0·300 g. 목표 1.5."""
import json, datetime, sys, math
import fea_global as F, fea_core as C, legs2 as L
A = lambda D, d: F.pipe(D, d)['A']
# 이름: (바깥 관 D, d), [(겉, 안, 길이) 속 관들], 살 것
OPT = {
 '지금: Ø20/18 + 속관 Ø18/14 × 500': ((20, 18), [(17.75, 14, 500)]),
 '가1: 속관을 Ø18/12 × 500 로': ((20, 18), [(17.75, 12, 500)]),
 '가2: 속관을 Ø18/10 × 500 로': ((20, 18), [(17.75, 10, 500)]),
 '가3: 속관 대신 꽉 찬 봉 Ø18 × 500': ((20, 18), [(17.75, 0, 500)]),
 '가4: 속관을 Ø18/12 × 600 로': ((20, 18), [(17.75, 12, 600)]),
 '가5: 꽉 찬 봉 Ø18 × 600': ((20, 18), [(17.75, 0, 600)]),
 '나1: 지금 + 그 속 Ø14/10 × 240': ((20, 18), [(17.75, 14, 500), (13.8, 10, 240)]),
 '나2: 지금 + 그 속 꽉 찬 Ø14 × 240': ((20, 18), [(17.75, 14, 500), (13.8, 0, 240)]),
 '가6: 속관을 Ø18/10 × 600 로': ((20, 18), [(17.75, 10, 600)]),
 '나3: 속관을 Ø18/14 × 600 로 + 그 속 꽉 찬 Ø14 × 360': ((20, 18), [(17.75, 14, 600), (13.8, 0, 360)]),
 '다1: 바깥 Ø20/16 만 (속관 없음)': ((20, 16), []),
 '다2: 바깥 Ø20/16 + 속관 Ø16/12 × 500': ((20, 16), [(15.75, 12, 500)]),
 '다3: 바깥 Ø20/16 + 꽉 찬 봉 Ø16 × 500': ((20, 16), [(15.75, 0, 500)]),
}

def build(o):      # fea_global.model 에 보강안을 넣고, 스파 요소 이름을 구간별로
    (D, d), sl = OPT[o]; f0, S = F.model(); el = []
    for a, b, q, m, nm in f0.el:
        if nm.startswith('안쪽 스파'):
            y = abs(f0.X[a][1]+f0.X[b][1])/2; on = [t for t in sl if y < t[2]/2]; q = {k: F.pipe(D, d)[k]+sum(F.pipe(t[0], t[1])[k] for t in on) for k in 'AI'} | dict(J=F.pipe(D, d)['J']*1e-3, D=D); nm = '안쪽 스파 Ø20/18' if y < 60 else f'안쪽 스파 겹{len(on)}'
        el.append((a, b, q, m, nm))
    f0.el = el; f0.X = list(f0.X); return f0.build(), f0
def grams(o): (D, d), sl = OPT[o]; return A(D, d)*810*1.6e-3+sum(A(a, b)*l*1.6e-3 for a, b, l in sl)
def sf(q): v = {k: x for k, x in q['관'].items() if k.startswith('안쪽')}; k = max(v, key=lambda k: v[k][0]); return round(200/v[k][0], 2), k, v[k][1][1], {a: round(200/b[0], 2) for a, b in v.items()}
if __name__ == '__main__':
    R = {}; w0 = grams('지금: Ø20/18 + 속관 Ø18/14 × 500')

    for o in OPT:
        f, _ = build(o); M = F.masses(f); dm = (grams(o)-w0)/1e3; M = M+[(('w', 0), (F.XS, 0, F.ZS), dm)]; r = {}
        for nm, sv, mu, ro in (('곧게', None, 0., 0), ('옆 0.4', (0, 3.), .4, 0), ('옆 0.7', (0, 3.), .7, 0), ('옆 0.4 + 5도', (0, 3.), .4, 5), ('옆 0.7 + 5도', (0, 3.), .7, 5), ('앞으로 0.7', (-3., 0), .7, 0)):
            b = min((sf(F.drop_sus(f, M+([(('f', 235), (202.5, 0, -22.), pay)] if pay else []), 1.39, L.suscurve(mu, .2, 8.), T=.3 if ro else .22, slide=sv, mu=mu, roll=ro))+(pay,) for pay in (0, .3)), key=lambda t: t[0]); r[nm] = dict(안전율=b[0], 구간=b[1], y=b[2], 구간마다=b[3], 짐=b[4])
        W = sum(m[2] for m in M)*F.G0; st = {}
        for nm, my in (('정적 15.6 g 곧게', 0.), ('정적 15.6 g 옆 0.4', .4)):
            c = F.Case(f, M); [c.add(('f', F.XF[i]), (F.LEG[i][0], s*121.5, F.ZG), (0, my*15.6*W/4, 15.6*W/4)) for i in (0, 1) for s in (1, -1)]; c.run(); v = {k: x for k, x in c.stress().items() if k.startswith('안쪽')}; k = max(v, key=lambda k: v[k][0]); st[nm] = dict(안전율=round(float(200/v[k][0]), 2), y=v[k][1][1])
        R[o] = dict(더하는_g=round(dm*1e3, 1), 호버_분_변화=round(5.7*((6.938/(6.938+dm))**1.5-1), 3), 시간풀이=r, 정적=st); print(o, f'{dm*1e3:+.0f} g', {k: (v['안전율'], v['y']) for k, v in r.items()}, {k: v['안전율'] for k, v in st.items()}, flush=True)
    json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=F.P['git'], 재현='python tools/fea_geom.py; python tools/spar_options.py', 뜻=__doc__, 안=R)), open(C.ROOT/'results_2m/spar_options.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
