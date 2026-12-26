"""안쪽 스파를 y 450 에서 끝낼지 495 까지 늘릴지 견줌 -> out/spar_opts.json. python spar_opts.py [이름 | final]
두 보 + 진짜 단면 굳기 (seat_opts.py). 하중 = wing_loads.py 의 두 경우. 틈 0.1~0.3, 굳기 ±25 %, 맞댄 면이 하나씩 떨어진 경우. 안쪽 스파는 늘 마름, 바깥 스파는 붙임."""
import seat_beam as B; from seat_beam import *
T_ = json.load(open(HERE/'out/seat_opts.json', encoding='utf8')); SR0 = json.load(open(HERE/'out/seat_ring.json', encoding='utf8'))['rows']['바깥']
CASE = [('3.8 g', 3.8, 0), ('3 g + 에일러론', 3., 1), ('3 g - 에일러론', 3., -1), ('1 g + 에일러론', 1., 1)]; NEED = lambda n: 2. if n.startswith('풀') else 1.8
def solve(D, bonds=(True,), quick=False):      # D: y1 끝, inn = [(y0, y1, 종류)], out411 종류, band, relief = [(관, y0, y1, 틈)]
    B.RIM = D['band'] or 1.85
    def sec(i, y, bd=False):
        if i: k_ = next((k for a, b, k in D['inn'] if a <= y <= b), 'T'); q = T_['in '+k_]
        elif y <= 414: q = T_['out '+D['out411']]
        else: z = lambda v: 2 if v < 429 else (4 if D.get('noout') else 3) if v <= 453 else 4 if v < 641 else 5 if v < 645 else 6 if v <= 648 else 7 if v < 820 else 8; q = [r for r in SR0 if r['y'] > 414 and z(r['y']) == z(y) and not (D.get('noout') and 429 < r['y'] < 453)]
        return tuple(float(np.interp(y, [r['y'] for r in q], [r[n] for r in q])) for n in (('kg', 's1g') if bd else ('k', 's1')))
    B.sec = sec; B.XG = lambda i, y: sum(g for j, a, b, g in D['relief'] if j == i and a <= y <= b)
    xs = K.spar(431)[0]; xi = W['inner']['x']; sh_ = {}
    for y in np.arange(111, 1001, 10.): u, l = G.foil(y, G.at(y)[2]); A, c, _ = S.shell(y); z = (u-l)/2*c; t = 1. if y < 411 else .5; sh_[y] = (EP_*2*np.trapezoid(z*z, G.U*c)*t, 950*4*A*A*t/(2.05*c), z.max())
    ky = np.array(list(sh_)); tb = [np.array([q[i] for q in sh_.values()]) for i in range(3)]; sh = lambda y: tuple(float(np.interp(y, ky, tb[i])) for i in (0, 1)); zm = lambda y: float(np.interp(y, ky, tb[2])); O = {}
    for st, cut in (('풀 붙음', ()), ('y 411 떨어짐', (411.,)), ('y 645 떨어짐', (645.,)), ('y 820 떨어짐', (820.,))):
        for bo_ in bonds:
            bi = lambda y: ('R', 0, False) if y < 411 else ('T' if not any(a <= y <= b for a, b, _ in D['inn']) else 'R', 0, False); bo = lambda y: ('R', 0, y <= 316 or y >= 391) if y < 411 else ('T' if 414 < y < 429 or (429 if D.get('noout') else 453) <= y < 641 or y > 648 else 'R', 0, bo_)
            tubes = [(0., 300., 903., EC*I(16, 14), False, bo), (-(xs-xi), 30., D['y1'], EC*I(20, 16), True, bi)]; best = {}
            for (cn, nz, k), g, kc, cr in itertools.product(CASE, (.1, .3) if quick else (.1, .2, .3), (.75, 1.25) if quick else (.75, 1., 1.25), (False, True)):
                if cr and bo_ and D['inn'][0][0] < 415 and len(D['inn']) == 1: continue
                C, ln, Mf, it = B.run(tubes, sh, 111., 1000., cut, wing_load(nz, k), kc, g, cr, 3.); hub = float(sum(abs(p)*3 for q, p in zip(C, ln) if q[5] and 382 <= q[6] < 411)); best['허브 N'] = max(best.get('허브 N', (0,)), (round(hub), 0, cn, g, kc))
                for q, p in zip(C, ln):
                    if q[6] < 411 or (cr and q[7] == 'T'): continue
                    kk, s1 = sec(q[5], q[6], q[8]); lim = S.PLA/(abs(p)*s1+1e-9); key = ('안쪽 ' if q[5] else '바깥 ')+('뿌리 띠' if q[6] <= 414 else '구멍')
                    if lim < best.get(key, (1e9,))[0]: best[key] = (round(float(lim), 2), round(float(abs(p)), 2), float(q[6]), cn, g, kc, cr)
                for y_, M in Mf.items():
                    if y_ in cut: continue
                    s_ = abs(M)*zm(y_)/(sh(y_+1)[0]/EP_)*.5/(B.RIM if y_ < 500 else D.get('r645', 1.85) if y_ < 700 else D.get('r820', .5)); key = f'풀 y {y_:.0f}'
                    if S.EP/s_ < best.get(key, (1e9,))[0]: best[key] = (round(float(S.EP/s_), 2), round(abs(M)/1e3, 2), y_, cn, g, kc, cr)
                if it > 290: best['안 모임'] = (0, cn, g, kc)
            O[st+('' if bo_ else ', 바깥 마름')] = best
    return O
def show(nm, O):
    bad = [(st, k, v[:4]) for st, b in O.items() for k, v in b.items() if k != '허브 N' and v[0] < NEED(k)]; print('==', nm, '통과' if not bad else f'미달 {len(bad)}'); [print('   ', k, *(f"{b.get(k, ('-',))[0]}" for b in O.values()), '|', min((b[k] for b in O.values() if k in b), key=lambda v: v[0] if k != '허브 N' else -v[0])) for k in dict.fromkeys(k for b in O.values() for k in b)]
RL = (1, 411., 426., .4)
X_ = dict(r645=2.3, r820=.95); OPT = {'짧은, 지금': dict(y1=450., inn=[(411, 414, 'B4.1'), (429, 453, 'R2')], out411='S4.1', band=4.1, relief=[]), '짧은, 띠 5': dict(y1=450., inn=[(411, 414, 'B5'), (429, 453, 'P')], out411='S4.1', band=5., relief=[]),
 '긴, 띠 없음 R': dict(y1=495., inn=[(411, 414, 'B0'), (474, 498, 'R')], out411='B0', band=0., relief=[RL]), '긴, 띠 없음 R2': dict(y1=495., inn=[(411, 414, 'B0'), (474, 498, 'R2')], out411='B0', band=0., relief=[RL]), '긴, 띠 없음 P': dict(y1=495., inn=[(411, 414, 'B0'), (474, 498, 'P')], out411='B0', band=0., relief=[RL]),
 '긴, 띠 3 R2': dict(y1=495., inn=[(411, 414, 'B3'), (474, 498, 'R2')], out411='S0', band=3., relief=[RL]), '긴, 띠 4.1 R2': dict(y1=495., inn=[(411, 414, 'B4.1'), (474, 498, 'R2')], out411='S4.1', band=4.1, relief=[RL]),
 '고침1 고리 424~453': dict(y1=450., inn=[(411, 414, 'B4.1'), (424, 453, 'R2')], out411='S4.1', band=4.1, relief=[], **X_), '고침2 끝 7 mm 꽉': dict(y1=450., inn=[(411, 414, 'B4.1'), (429, 445.5, 'R2'), (445.6, 453, 'P')], out411='S4.1', band=4.1, relief=[], **X_), '고침3 고리 420~453': dict(y1=450., inn=[(411, 414, 'B4.1'), (420, 453, 'R2')], out411='S4.1', band=4.1, relief=[], **X_),
 '줄임1 고리 + 끝 6 mm 꽉': dict(y1=450., inn=[(411, 414, 'B4.1'), (429, 446.9, 'R'), (447, 453, 'P')], out411='S4.1', band=4.1, relief=[], **X_),
 '줄임2 고리 + 끝 4 mm 꽉': dict(y1=450., inn=[(411, 414, 'B4.1'), (429, 448.9, 'R'), (449, 453, 'P')], out411='S4.1', band=4.1, relief=[], **X_),
 '줄임3 고리 438 부터 + 끝 6 mm 꽉': dict(y1=450., inn=[(411, 414, 'B4.1'), (438, 446.9, 'R'), (447, 453, 'P')], out411='S4.1', band=4.1, relief=[], **X_),
 '최종 후보': dict(y1=450., inn=[(411, 414, 'B4.1'), (429, 446.9, 'R'), (447, 453, 'P')], out411='S4.1', band=4.1, relief=[], noout=1, **X_), '최종 후보, 패드 없음': dict(y1=450., inn=[(411, 414, 'B4.1'), (429, 446.9, 'R'), (447, 453, 'P')], out411='B4.1', band=4.1, relief=[], noout=1, **X_),
 '긴최종, 띠 3': dict(y1=495., inn=[(411, 414, 'B3'), (474, 491.9, 'R'), (492, 498, 'P')], out411='S0', band=3., relief=[RL], noout=1, **X_),
 '긴 고침, 띠 3 P': dict(y1=495., inn=[(411, 414, 'B3'), (474, 498, 'P')], out411='S0', band=3., relief=[RL], **X_)}
def final():      # params.json 의 모양을 모든 틈·굳기로 -> out/seat_beam.json (strength.py, README 가 씀)
    V = B.v2(); w = lambda n: .5+.45*(n-1); r = W['recv']; t = W['tip']; D = dict(y1=W['inner']['y1'], inn=[(411, 414, f"B{W['band411']:g}"), (r['y'], t[1]-.1, 'R'), (t[1], t[2], 'P')], out411=f"S{W['band411']:g}", band=W['band411'], relief=[], noout=1, r645=w(W['rims']['645']), r820=w(W['rims']['820'])); O = solve(D, bonds=(True, False)); show('최종', O)
    (HERE/'out/seat_beam.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), design=D, note='[안전율, N/mm 또는 N·m, y, 하중, 틈, 굳기 배수, 한 줄 구멍 뭉개짐]', rows=O, V2=V), ensure_ascii=False, indent=1, default=float), encoding='utf8')
if __name__ == '__main__' and sys.argv[1:] == ['final']: final()
elif __name__ == '__main__':
    F_ = HERE/'out/spar_opts.json'; R = json.load(open(F_, encoding='utf8'))['rows'] if F_.exists() else {}
    for n, d in OPT.items():
        if len(sys.argv) < 2 or sys.argv[1] in n: R[n] = solve(d, bonds=(True, False) if '최종' in n else (True,), quick=True); show(n, R[n])
    (HERE/'out/spar_opts.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), opts=OPT, rows=R), ensure_ascii=False, indent=1, default=float), encoding='utf8')
