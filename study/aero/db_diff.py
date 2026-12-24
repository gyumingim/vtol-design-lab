"""두 판 계수표에서 바뀐 값. python db_diff.py <옛> <새>"""
import json, sys
a, b = (json.load(open(f, encoding='utf8')) for f in sys.argv[1:3]); g = lambda d, k, al, be: d['static'][k][d['alpha_deg'].index(al)][d['beta_deg'].index(be)] if al in d['alpha_deg'] else None
print('| 받음각, 옆미끄럼 | 계수 | 옛 | 새 |\n|---|---|---|---|')
for al, be in ((3., 0.), (3., 5.), (3., 10.), (0., 20.), (0., 30.), (0., 45.), (0., 60.), (0., 90.), (15., 0.), (20., 0.), (30., 0.), (45., 0.), (90., 0.), (-90., 0.), (180., 0.), (180., 30.), (180., 60.)):
    for k in ('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn'):
        o, n = g(a, k, al, be), g(b, k, al, be)
        if o is None or abs(o-n) > max(.002, .03*abs(o)): print(f'| {al:g}, {be:g} | {k} | {"없음" if o is None else f"{o:.4f}"} | {n:.4f} |')
n = 0; m = 0.
for i, al in enumerate(a['alpha_deg']):
    if not -8 <= al <= 12: continue
    for j, be in enumerate(a['beta_deg']):
        if abs(be) <= 10:
            for k in a['static']: m = max(m, abs(a['static'][k][i][j]-g(b, k, al, be)))
print(f'\n받음각 -8~12도, 옆미끄럼 10도 안에서 가장 큰 변화 {m:.5f}')
