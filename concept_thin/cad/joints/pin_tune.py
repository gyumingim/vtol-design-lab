"""먼 받침 (C2) 과 B8R 의 벌어진 구멍을 함께 고름: 뽑기 오차와 재료 굳기를 바꿔 가며 가장 나쁜 안전율을 봄. python pin_tune.py scan | final -> out/pin_tune.json
모양 (반지름 틈, mm): 먼 받침 g = g0 + A s + B (2t-1)^2 꼴, s = 안쪽 끝에서 1, 바깥 끝에서 0. B8R: gB + Ab (바깥쪽, 날개 쪽 끝에서 가장 큼).
바꿔 보는 것: 구멍 지름 ±0.1 (반지름 ±0.05), 벌어진 양 ±0.05 (반지름), PLA 무름 x0.8 / 1.25, B8R 굳기 500 / 1500 N/mm/mm (가정), 하중 0.5 / 1.0 배, 위 / 아래."""
import sys, itertools; from pin_beam import *
tube = lambda y: E*(I(14) if 70 < y < 150 else I(14, 10))
def gap(Yc, A, B, g0): s = (Yc[-1]+2-Yc)/(Yc[-1]-Yc[0]+4); return g0+A*s+B*(2*s-1)**2
def other(rf, Z):      # 구멍 곁 밖 (덩어리 앞 경사, 껍질) 최대 주응력과 세움판 전단 (99 %). 잡아 둔 y 160 앞은 뺌
    s = np.tensordot(rf, Z['SG'], 1); M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; e = np.linalg.eigvalsh(M); x, y, z, r = Z['P'][:, :4].T; k = (y > 160) & (r > 7.75) & ((r >= 12) | (y <= Z['box'][0])); i = int(np.argmax(np.abs(e).max(1)*k)); a, b = Z['box'][4:6]; w = (y > a) & (y < b) & (x < Z['box'][2]-1) & (r > 12); return float(np.abs(e[i]).max()), [round(float(v), 1) for v in (x[i], y[i], z[i])], float(np.percentile((e[w, 2]-e[w, 0])/2, 99))
def worst(Zs, A, B, Ab, full=False):
    o = []
    for (d, Z) in Zs.items():
        for eb, ef, sc, kB, eB, f in (itertools.product((-.05, .05), (-.05, .05), (.8, 1.25), (500., 1500.), (-.05, .05), (.5, 1.)) if full else [(-.05, -.05, .8, 1500., -.05, 1.), (.05, -.05, .8, 1500., -.05, 1.), (-.05, .05, .8, 500., .05, 1.), (.05, .05, .8, 500., .05, 1.), (.05, .05, 1.25, 500., .05, 1.), (-.05, -.05, 1.25, 1500., -.05, 1.)]):
            u, y, pb, rf, rr, yb = solve(F*f, tube, Z['Yc'], np.maximum(gap(Z['Yc'], max(A+ef, 0), B, .15+eb), 0), C=Z['C'], scaleC=sc, kB=kB, nogap=True, coneB=max(Ab+eB, 0)); M115 = float((pb*(115-yb)).sum()*(yb[1]-yb[0]))
            o.append(dict(dir=d, e_bore=eb, e_flare=ef, soft=sc, kB=kB, e_B8R=eB, load=f, sf=round(20/stress(rf, Z), 2), rest=(ot := other(rf, Z) if full and f == 1. else (0., [], 0.))[0], rest_at=ot[1], web=ot[2], far_N=round(float(rf.sum())), far_y=round(float((rf*Z['Yc']).sum()/rf.sum()), 1), rib_N=round(float(rr)), B8R_ratio=round(float(pb.max()*f/(F*f/20)), 2) if f == 1. else 0., B8R_y=round(float((pb*yb).sum()/pb.sum()), 1), M_Nm=round(float(rf@(Z['Yc']-115))/1e3, 1)))
    return o
def load_(): return {d: {k: v for k, v in np.load(H/f'out/pin_unit_{q}.npz').items()} for d, q in (('위', 'u'), ('아래', 'd')) if (H/f'out/pin_unit_{q}.npz').exists()}
if __name__ == '__main__':
    Zs = load_(); print(list(Zs), flush=True)
    if sys.argv[1] == 'scan':
        for Ab in (.3, .4, .5):
            for B in (0., .05, .1):
                for A in (.12, .15, .18, .21, .25):
                    o = worst(Zs, A, B, Ab); w = min(o, key=lambda q: q['sf']); print('Ab', Ab, 'B', B, 'A', A, '| 최소 SF', w['sf'], (w['e_bore'], w['e_flare'], w['soft']), '| B8R 최대/평균', max(q['B8R_ratio'] for q in o), [q['sf'] for q in o], flush=True)
    else:
        W = json.load(open(H/'params.json', encoding='utf8'))['wing']; A, B, Ab = W['far_flare'], W['far_crown'], W['b8r_flare']; o = worst(Zs, A, B, Ab, True); n = [q for q in o if q['load'] == 1.]; w = min(o, key=lambda q: q['sf']); print('가장 나쁜', w); print('SF 분포', np.percentile([q['sf'] for q in n], [0, 5, 25, 50, 100]).round(2), '1.8 아래', sum(q['sf'] < 1.8 for q in n), '/', len(n)); print('B8R 최대/평균', max(q['B8R_ratio'] for q in n), '힘 가운데', min(q['B8R_y'] for q in n), max(q['B8R_y'] for q in n), 'M115', min(q['M_Nm'] for q in n), max(q['M_Nm'] for q in n), '먼 힘', min(q['far_N'] for q in n), max(q['far_N'] for q in n), '먼 y', min(q['far_y'] for q in n), max(q['far_y'] for q in n))
        ro = max(n, key=lambda q: q['rest']); print('구멍 밖 최대', round(ro['rest'], 1), ro['rest_at'], '세움판 전단', round(max(q['web'] for q in n), 2)); [print(d, '최소', min(q['sf'] for q in n if q['dir'] == d)) for d in Zs]
        (H/'out/pin_tune.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), T=T, far_flare=A, far_crown=B, b8r_flare=Ab, worst=w, rest=ro['rest'], rest_at=ro['rest_at'], web_tau=max(q['web'] for q in n), n=len(n), below=sum(q['sf'] < 1.8 for q in n), M_max=max(q['M_Nm'] for q in n), far_N_max=max(q['far_N'] for q in n), b8r_ratio_max=max(q['B8R_ratio'] for q in n), rows=o), ensure_ascii=False, indent=1), encoding='utf8')
