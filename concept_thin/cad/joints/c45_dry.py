"""C45: x 296 뒤에 풀이 없을 때 (D) 와 다 붙였을 때 (F) 를 같은 격자에서 나란히. python c45_dry.py H2 [H1]  -> 표를 찍고 out/c45_dry.json
합격: 비행·착지 살 1.7 (2 mm 평균), 한 칸 1.2, 층 1.5, 인서트 1.8. 69 N·m 와 볼트 끊김도 같은 자로 적음. 풀: 약하게 본 세기 (sig) 로 풀어 0.5 % 넘게 끊기거나 안 멈추면 못 미침."""
import sys, json, numpy as np; from pathlib import Path; from c45_foot import ring, Q, H; OUT = {}
def load(n):
    f = H/f'out/c45k_{n}.json'
    if not f.exists(): return
    for r in json.loads(f.read_text(encoding='utf8'))['rows']:
        D = np.load(H/f'out/c45s_{n}_{r["case"]}.npz'); lo = dict(pull=(99,), push=(99,), layer=(99,)); ce = 99
        for x, z in Q['screws']:
            for q in (1, -1):
                t = ring(D['c'], D['s'], D['em'], r['h'], x, z, q)
                for k in lo: lo[k] = min(lo[k], (t['평균2'][k]['여유'], x*q, t['평균2'][k]['자리']), key=lambda v: v[0])
                ce = min(ce, *[t['한칸'][k]['여유'] for k in ('pull', 'push')])
        last = r['last_change'], r.get('last', 0); p = {q['pin'][0]: q for q in r['pins']}; dr = np.mean([1]) and r['cheek_open']; s = {(a[0], a[1], a[2]): a for a in r['screws']}; m = (1.7, 1.2, 1.5, 1.8)
        v = (min(r['pla2'], lo['pull'][0], lo['push'][0]), min(r['pla_cell'], ce), min(r['layer2'], lo['layer'][0]), r['insert']); torn = (r['soft_tube'][1], r['soft_cheek'][1]); soft = (r['soft_tube'][0], r['soft_cheek'][0]-dr)
        slip = {x: max([a[3] for a in r['screw_slip'] if a[0] == x]) for x in (300, 320)}; OUT[f'{n} {r["case"]}'] = o = dict(h=r['h'], case=r['case'], dry=r['dry'], sgap=r['sgap'], sig=r['sig'], it=r['it'], 살=v[0], 칸=v[1], 층=v[2], 인서트=v[3], 살_자리=r['pla2_at'], 나사_둘레=lo, 풀_무름=[round(a, 3) for a in soft], 풀_끊김=[round(a, 4) for a in torn], 나사_미끄럼=slip, 나사_힘={x: max(round(float(np.hypot(a[3], a[5]))) for a in r['screws'] if a[0] == x) for x in (272, 300, 320)}, 핀310=dict(M=p[310]['M_Nm'], V=p[310]['V'], 휨=round(880/max(p[310]['bend_MPa'], 1e-3), 1)), 못미침=[k for k, a, b in zip(('살', '칸', '층', '인서트'), v, m) if a < b]+(['풀'] if max(torn) > .005 or r.get('last', 0) > .0015 else []), 돌림=r['rot_deg'])
        print(f"{n:6s} {r['case']:11s} 살 {v[0]:.2f} 칸 {v[1]:.2f} 층 {v[2]:.2f} 인서트 {v[3]:.1f} | 무름 관 {soft[0]:.0%} 볼 {soft[1]:.0%} 끊김 {torn[0]:.1%} {torn[1]:.1%} it {r['it']} | 미끄럼 300 {slip[300]:.2f} 320 {slip[320]:.2f} 힘 {o['나사_힘']} | 핀310 {p[310]['M_Nm']} Nm {p[310]['V']} N | 관 {r['tube_x_MPa']} | {','.join(o['못미침']) or '넘음'} | 자리 {r['pla2_at']} {lo['pull'][1:]}")
if __name__ == '__main__':
    for pre in sys.argv[1:]: [load(pre+n) for n in (('F25', 'F25j', 'F25u', 'F25fy', 'F25n', 'F25t', 'm25', 'm30', 'S50', 'S25', 'H50', 'K50', 'K25', 'TK50', 'TK25') if pre[0] == 'L' else ('D25', 'D25b', 'F25', 'Z25', 'D33', 'F33', 'Z33', 'D42', 'F42', 'A25', 'A33', '25'))]
    (H/'out/c45_dry.json').write_text(json.dumps(OUT, ensure_ascii=False, indent=1), encoding='utf8')
