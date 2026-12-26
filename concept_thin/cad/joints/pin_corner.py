"""먼 받침 (C2) 과 B8R 벌어진 구멍: 한 번 고르고 모든 모서리를 풂. python pin_corner.py -> out/pin_tune.json, out/b8r_pressure.json
띠 두 가지: print = 구멍 지름 ±0.10, 벌어짐 반지름 ±0.05 (뽑은 그대로). gauge = 지름 ±0.05, 벌어짐 ±0.025 (원뿔 게이지로 양끝을 다 재고 다듬은 것만).
모서리 64 = 구멍 2 x 벌어짐 2 x PLA 굳기 ±25 % x B8R 굳기 500 / 1500 (가정) x B8R 벌어짐 2 x 하중 0.5 / 1. 위, 아래 따로."""
import itertools, sys; from pin_tune import *
BAND = dict(print=(.05, .05), gauge=(.025, .025), gauge_bore_only=(.025, .05))
def slim(Z): P = Z['P']; b = Z['box'][0]; k = (P[:, 3] > 7.75) & (P[:, 3] < 12) & (P[:, 1] > b); return dict(Z, SG=Z['SG'][:, k], P=P[k])
def one_(Zs, Zf, d, A, Ab, c, det=False):
    eb, ef, sc, kB, eB, f = c; Z = Zs[d]; Y = Z['Yc']; h = (Y[1]-Y[0])/2; s = (Y[-1]+h-Y)/(Y[-1]-Y[0]+2*h); g = np.maximum(.15+eb+max(A+ef, 0)*s, 0); cb = max(Ab+eB, 0); u, y, pb, rf, rr, yb = solve(F*f, tube, Y, g, C=Z['C'], scaleC=sc, kB=kB, nogap=True, coneB=cb); n = float(pb.sum())
    # 맞은편 면에 닿나: B8R 지름 틈 0.4 + 벌어짐 두 배, 먼 받침 g 두 배
    ob = float((-solve.dB-2*(.2+cb*(yb-33.6)/21.9)).max()); of = float((-solve.wf-g).max()); o = dict(dir=d, e_bore=eb, e_flare=ef, comp=round(sc, 2), kB=kB, e_B8R=eB, load=f, sf=round(20/stress(rf, Z), 3), far_N=round(float(rf.sum()), 1), far_y=round(float((rf*Y).sum()/rf.sum()), 1), far_edge_in=round(float(rf[0]/rf.sum()), 3), far_edge_out=round(float(rf[-1]/rf.sum()), 3), ratio=round(float(pb.max()*len(pb)/n), 2), b8y=round(float((pb*yb).sum()/n), 2), M326=round(float((pb*(yb-32.6)).sum()/1e3), 2), other_b8=round(ob, 3), other_far=round(of, 3), M115=round(float(rf@(Y-115))/1e3, 2), lift=round(float(solve.zb), 3))
    if det: o.update(zip(('rest', 'rest_at', 'web'), other(rf, Zf[d]))); o.update(y=yb.tolist(), p=pb.round(3).tolist(), far_bands=rf.round(1).tolist())
    return o
def corners(b, full): eb, ef = BAND[b]; return list(itertools.product((-eb, eb), (-ef, ef), (.8, 1/.75), (500., 1500.), (-ef, ef), (.5, 1.) if full else (1.,))) if full else [(-eb, -ef, .8, 1500., -ef, 1.), (-eb, -ef, 1/.75, 500., ef, 1.), (eb, ef, 1/.75, 500., ef, 1.), (-eb, ef, 1/.75, 500., -ef, 1.)]
if __name__ == '__main__':
    Zf = load_(); Zs = {d: slim(Z) for d, Z in Zf.items()}; assert len(Zs) == 2 and all(abs(Z['box'][1]-C_['pin_seat'][1]) < .1 for Z in Zs.values() for C_ in [json.load(open(H/'params.json', encoding='utf8'))['wing']]); best = None
    for Ab in (.4, .45, .5):
        for A in (.15, .18, .21, .24, .27):
            v = {b: [one_(Zs, Zf, d, A, Ab, c) for d in Zs for c in corners(b, False)] for b in ('print', 'gauge')}; r = {b: min(q['sf'] for q in k) for b, k in v.items()}; m = {b: max(q['M326'] for q in k) for b, k in v.items()}; print('B8R', Ab, 'C2', A, r, 'M326', m, 'B8R 최대/평균', {b: max(q['ratio'] for q in k) for b, k in v.items()}, flush=True); r['gauge'] = min(r['gauge'], 1.8*7.2/m['gauge'])      # 몸통 옆 나사: y 32.6 둘레 7.2 N·m 까지 (몸통 담당). 두 여유 가운데 작은 쪽을 키움
            if best is None or r['gauge'] > best[0]: best = (r['gauge'], A, Ab)
    _, A, Ab = best; out = {}
    for b in BAND:
        o = [one_(Zs, Zf, d, A, Ab, c, True) for d in Zs for c in corners(b, True)]; n = [q for q in o if q['load'] == 1.]; w = min(o, key=lambda q: q['sf']); pk = max(n, key=lambda q: q['ratio']); ro = max(n, key=lambda q: q['rest'])
        out[b] = dict(band=BAND[b], n=len(o), worst=w, below=sum(q['sf'] < 1.8 for q in o), below_full=sum(q['sf'] < 1.8 for q in n), n_full=len(n), worst_by_dir={d: min(q['sf'] for q in o if q['dir'] == d) for d in Zs}, b8_peak=pk, b8y_max=max(q['b8y'] for q in n), b8y_min=min(q['b8y'] for q in n), M326_max=max(q['M326'] for q in n), other_b8=max(q['other_b8'] for q in o), other_far=max(q['other_far'] for q in o), rest=ro['rest'], rest_at=ro['rest_at'], web_tau=max(q['web'] for q in n), M_max=max(q['M115'] for q in n), far_N_max=max(q['far_N'] for q in n), far_y=[min(q['far_y'] for q in n), max(q['far_y'] for q in n)], lift=[min(q['lift'] for q in n), max(q['lift'] for q in n)], rows=[{k: v for k, v in q.items() if k not in ('y', 'p', 'far_bands')} for q in o])
        print(b, {k: v for k, v in out[b].items() if k not in ('rows', 'worst', 'b8_peak')}, flush=True); print('  가장 나쁜', {k: v for k, v in w.items() if k not in ('y', 'p')}); print('  B8R 가장 몰림', {k: v for k, v in pk.items() if k not in ('y', 'p', 'far_bands')}, flush=True)
    st = datetime.datetime.now().isoformat(timespec='seconds'); (H/'out/pin_tune.json').write_text(json.dumps(dict(made=st, T=T, seat=[181, 235], far_flare=A, far_crown=0., b8r_flare=Ab, bands=out), ensure_ascii=False, indent=1), encoding='utf8')
    ps = lambda q: dict(corner={k: q[k] for k in ('dir', 'e_bore', 'e_flare', 'comp', 'kB', 'e_B8R')}, y=q['y'], N_per_mm=q['p'], net_N=round(sum(q['p']), 1), M_about_32p6_Nm=q['M326'], center_y=q['b8y'], peak_over_mean=q['ratio'], other_side=q['other_b8'])
    (H/'out/b8r_pressure.json').write_text(json.dumps(dict(made=st, note='보와 탄성 받침 모델 (B8R 굳기 500/1500 N/mm/mm 는 가정). 한쪽 면만 누름. other_side > 0 이면 맞은편 면에도 닿음 (그 힘은 안 풀림). 압력은 + = 핀이 누르는 쪽', cone=dict(y0=33.6, D0=14.4, y1=55.5, D1=round(14.4+2*Ab, 2)), bands={b: dict(peak=ps(v['b8_peak'])) for b, v in out.items()}), ensure_ascii=False, indent=1), encoding='utf8')
