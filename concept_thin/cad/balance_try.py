"""배치 표 (layout.py 의 items) 로 안정 여유 8.0 % (꼬리 효율 0.8, 100 km/h 꼬리관 휨 넣음 = sm08_flex100) 에 드는 코 납과 전체 무게. 열린 줄마다 경우를 나눔. AVL 이 있는 데스크톱에서만.
python runjob.py 15 balance_try.py   -> 화면"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from layout import *
p = json.loads(json.dumps(P)); mac = G.ref()[1]; T, tb = p['tail'], p['tube']; fl = 1/(1+.5*1.225*(100/3.6)**2*T['b']*(T['cr']+T['ct'])/1e6*4.4*np.cos(np.radians(T['G']))**2*.9*.62**2/(2*E_C*It(tb['D'], tb['d'])*1e-12))
def base(bx): q = dict(p, ballast=0, bat_x=bx); Q, i = packing(q); I, M, x, z = balance(q, {r['k']: r['c'] for r in Q if 'c' in r}); return I, M, x, z, i
I0, M0, x0, z0, _ = base(p['bat_x']); nt = aero.neutral(p, (x0, z0)); sm = lambda x, e: (float(aero.eta(nt, (x0, z0), e, mac))+p['np_prop']-x)/mac*100; print('납 0: 무게', round(M0, 1), 'cg', round(x0, 2), '여유 .8/.9/.8 휨', [round(sm(x0, e), 2) for e in (.8, .9, .8*fl)])
K = {}
for q in I0: K[q['kind']] = K.get(q['kind'], 0)+q['m']
print('근거별 g', {k: round(v) for k, v in K.items()}); xm = 207.5
C = [('있을 법한 값: 클램프 13.0, FC 폼', []), ('FC 방진 받침으로 되돌림', [(9, 143)]), ('클램프 11.1 (볼트 든 값)', [(-15.2, xm)]), ('클램프 11.1 이 맨 클램프', [(22, xm)]), ('나쁜 쪽: 맨 클램프 + 방진 받침', [(22, xm), (9, 143)]), ('있을 법한 값 + GPS 8 g 을 x 370 에서 120 으로', [(-8, 370), (8, 120)]), ('있을 법한 값 + 납을 x -90 으로 (참고, 자리 확인 안 함)', 'X')]
for bx in (p['bat_x'],):
    I, M, x, z, i = base(bx); print('배터리 x', bx, '부딪힘', i['bad'], i['route_bad'])
    for n, A in C:
        xb = -90. if A == 'X' else p['ballast_x']; A = [] if A == 'X' else A
        m = M+sum(a for a, _ in A); s = M*x+sum(a*b for a, b in A); L = next(b for b in np.arange(0, 80, .5) if sm((s+b*xb)/(m+b), .8*fl) >= 8.); print('  ', n, '| 납', L, '| 전체', round(m+L, 1), '| 한계까지', round(p['wmax']-m-L, 1), flush=True)
# 배터리 무게: 자리 (bat_x) 는 그대로, 납을 다시 맞춰 여유 8.0 % 와 무게 한계를 둘 다 지키는 가장 무거운 배터리
mb = next(c[2] for c in p['bat_cases']); xb = p['ballast_x']; I, M, x, z, i = base(p['bat_x'])
def tot(A, b):
    m = M+sum(a for a, _ in A)+b-mb; s = M*x+sum(a*c for a, c in A)+(b-mb)*p['bat_x']; L = next(l for l in np.arange(0, 200, .5) if sm((s+l*xb)/(m+l), .8*fl) >= 8.); return m+L, L, sm((s+L*xb)/(m+L), .8*fl)
for n, A in C[:5]:
    ok = [b for b in np.arange(540, 760, 1.) if tot(A, b)[0] <= p['wmax']]; print('배터리', n, '| 가장 무거운 것', max(ok, default=None), '|', *[f'{b:g} g: 전체 {v[0]:.1f}, 납 {v[1]:g}, 여유 {v[2]:.2f};' for b in sorted({max(ok, default=617.), 617., 685., 711.}) for v in (tot(A, b),)], flush=True)
# 클램프 하나 (볼트까지) 의 무게 c 에 따른 가장 무거운 배터리: 클램프 8개, 표는 13.0 g 으로 셈. 폼 테이프 / 방진 받침 (+9)
for c in (11.1, 11.5, 12., 13., 13.5, 14., 15., 15.75, 16.): print('클램프', c, *[max((b for b in np.arange(520, 760, 1.) if tot([(8*(c-13), xm)]+e, b)[0] <= p['wmax']), default=None) for e in ([], [(9, 143)])], flush=True)
# 줄이는 길 (있을 법한 값에서 하나씩, 그다음 겹쳐서). (g, x)
SV = [('붐 테이프를 얇은 것 (70 g/m2) 으로', [(-6.7, 195)]), ('벨크로·묶음끈 20 에서 10 으로', [(-10, 228)]), ('예비 BEC 와 다이오드를 뺌', [(-9, 243)]), ('GPS 를 x 120 으로', [(-8, 370), (8, 120)])]
SV += [('테이프 + 벨크로', SV[0][1]+SV[1][1]), ('테이프 + 벨크로 + 예비 BEC', SV[0][1]+SV[1][1]+SV[2][1])]
for n, A in SV:
    for e, w in (([], '있을 법한'), ([(22, xm), (9, 143)], '나쁜 쪽')): print('줄이기', n, w, '|', *[f'{b:g} g 배터리: {v[0]:.1f} 납 {v[1]:g};' for b in (617., 575.) for v in (tot(A+e, b),)], '| 배터리 한계', max((b for b in np.arange(480, 760, 1.) if tot(A+e, b)[0] <= p['wmax']), default=None), flush=True)
for b in (575., 600., 617., 650., 700.): v = tot([], b); print('배터리', b, '전체', round(v[0], 1), '납', v[1])
for bx in (62., 60., 58.):
    I, M, x, z, i = base(bx); L = next(l for l in np.arange(0, 80, .5) if sm((M*x+l*xb)/(M+l), .8*fl) >= 8.); print('배터리 x', bx, '납', L, '전체', round(M+L, 1), '부딪힘', i['bad'], i['route_bad'], flush=True)
