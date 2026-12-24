"""접이 관절에 걸리는 굽힘 (N m): 착지를 시간에 따라 풀 때와 정적 15.6 g. python tools/fold_land.py -> results_2m/fold_land.json. 관절 자체 세기는 공개값이 없어 안전율은 안 냄 (하중 시험 무게를 정하는 데 씀)."""
import json, datetime
import fea_global as F, fea_core as C, legs2 as L
f, _ = F.model(); M = F.masses(f); Z = F.pipe(25, 23)['I']/12.5; R = {}
f.el = [(a, b, q, m, '관절 '+('앞' if f.X[a][0] < 207 else '뒤') if nm == '붐관 Ø25/23 바깥쪽' and min(abs(f.X[a][0]-1.25), abs(f.X[a][0]-416.75)) < .01 else nm) for a, b, q, m, nm in f.el]
for v in (1., 1.39, 2.13):
    for nm, sv, mu, ro, pi in (('곧게', None, 0., 0, 0), ('앞으로 0.7', (-3., 0), .7, 0, 0), ('앞으로 0.4', (-3., 0), .4, 0, 0), ('뒤로 0.7', (3., 0), .7, 0, 0), ('옆 0.7', (0, 3.), .7, 0, 0), ('옆 0.7 + 5도', (0, 3.), .7, 5, 0), ('뒤가 5도 먼저, 앞으로 0.4', (-3., 0), .4, 0, 5)):
        q = F.drop_sus(f, M, v, L.suscurve(mu, .2, 8.), T=.3 if ro or pi else .22, slide=sv, mu=mu, roll=ro, pitch=pi)['관']; R[f'{v*3.6:.1f} km/h {nm}'] = {k[3:]: round(q[k][0]*Z/1e3, 1) for k in ('관절 앞', '관절 뒤')}
O, _i = F.cases(f, M); S = {k: {('앞' if a[2] < 207 else '뒤')+('오' if a[1] > 0 else '왼'): round(float((m[1]**2+m[2]**2)**.5)/1e3, 1) for (a, b), (_, m) in c.link.items() if a[0] == 'b' and b[0] == 'b'} for k, c in O.items()}
for k, v in {**R, **S}.items(): print(k, v)
json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=F.P['git'], 뜻=__doc__, 시간풀이=R, 정적=S)), open(C.ROOT/'results_2m/fold_land.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
