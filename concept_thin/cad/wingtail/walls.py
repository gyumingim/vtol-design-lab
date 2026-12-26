"""만든 형상 (out/air.pkl) 에서 구멍 둘레 살을 다시 잰다. strength.py 가 쓰는 값이 잰 값보다 두꺼우면 거기서 실패한다. python walls.py"""
import hashlib, json, pathlib, pickle, numpy as np, make_wingtail as K
HERE = pathlib.Path(__file__).resolve().parent; D = pickle.load(open(HERE/'out/air.pkl', 'rb')); C = K.C; W, T, HI = C['wing'], C['tail'], C['hinge']; TM = np.asarray(K.TM)[:, :3]
A360 = np.radians(np.arange(0, 360, 3)+.3); AFT = np.radians(np.arange(-90, 91, 6)+.3)
def hits(name, p, ax, X, ang):      # 구멍 축의 점 p 에서 각 방향으로 나갈 때 겉면을 만나는 거리들
    v, f = D['air'][name]; t = np.asarray(v, float)[np.asarray(f)]; ax = np.asarray(ax, float); ax = ax/np.linalg.norm(ax); s = (t-p)@ax; t = t[(s.min(1) <= 0) & (s.max(1) >= 0)]; X = X-ax*(X@ax); X /= np.linalg.norm(X); Y = np.cross(ax, X); q = np.stack([(t-p)@X, (t-p)@Y, (t-p)@ax], -1)
    w = np.roll(q, -1, 1); c = (q[..., 2] > 0) != (w[..., 2] > 0); g = c.sum(1) == 2; q, w, c = q[g], w[g], c[g]; k = q[..., 2]/np.where(c, q[..., 2]-w[..., 2], 1); seg = (q+(w-q)*k[..., None])[c][:, :2].reshape(-1, 2, 2); out = []
    for a in ang:
        d = np.array([np.cos(a), np.sin(a)]); h, l = seg@np.array([-d[1], d[0]]), seg@d; m = (h[:, 0] > 0) != (h[:, 1] > 0); h, l = h[m], l[m]; r = l[:, 0]+(l[:, 1]-l[:, 0])*h[:, 0]/(h[:, 0]-h[:, 1]); out.append(np.sort(r[r > 0]))
    return out
def wall(*q): return np.array([r[1]-r[0] if len(r) > 1 else 0. for r in hits(*q)])      # 첫 재료의 두께 (없으면 0)
def bore(*q): return np.array([r[0] if len(r) else np.nan for r in hits(*q)])      # 첫 재료까지 (구멍 반지름)
def air_hash():      # 만든 그물의 지문 (0.01 mm 로 반올림). 단면 풀이가 이 그물로 한 것인지 봄
    h = hashlib.sha256()
    for n in sorted(D['air']): v, f = D['air'][n]; h.update(n.encode()); h.update((np.round(np.asarray(v, float), 2)+0.).tobytes()); h.update(np.asarray(f, np.int64).tobytes())
    return h.hexdigest()[:16]
wide = lambda n: .5+.45*(n-1)      # 벽 줄 수 -> 폭
def design():      # params.json 에서 두 보 풀이 (spar_opts.py final) 의 모양. strength.py 가 저장된 것과 견줌
    r, t = W['recv'], W['tip']; return dict(y1=W['inner']['y1'], inn=[[411, 414, f"B{W['band411']:g}"], [r['y'], t[1]-.1, 'R'], [t[1], t[2], 'P']], out411=f"S{W['band411']:g}", pad411=W['pad411'], band=W['band411'], relief=[], noout=1, r645=wide(W['rims']['645']), r820=wide(W['rims']['820']))
def stale():      # 저장된 풀이가 지금 모양의 것이 아니면 그 까닭
    J = lambda f: json.load(open(HERE/'out'/f, encoding='utf8')); h = air_hash(); o = [f'{f} 는 다른 그물로 푼 것' for f in ('seat_beam.json', 'sections.json', 'seat_ring.json', 'seat_opts.json') if J(f).get('air') != h]; d = J('seat_beam.json')['design']; n = json.loads(json.dumps(design())); m = J('meta.json')['params']
    return o+[f'seat_beam.json 의 {k} {d.get(k)} 가 params.json 의 {n[k]} 와 다름' for k in n if d.get(k) != n[k]]+[f'params.json 의 {k} 가 만든 형상 (meta.json) 과 다름' for k in ('wing', 'tail', 'hinge') if json.loads(json.dumps(C[k])) != m[k]]
def rows(fn, zs): return np.array([fn(z) for z in zs])
def measure():
    M = json.load(open(HERE/'out/meta.json', encoding='utf8')); o = {}
    for k, nm, kn, y0, ax in (('wing', '에일러론', W['knuckles'], 560, 1), ('tail', '러더베이터', T['knuckles'], 48, 2)):
        mv = D['move'][k]; h = np.array(M[k]['hinge']); Z = (h[1]-h[0])/np.linalg.norm(h[1]-h[0]); X = np.array([1., 0, 0]) if k == 'wing' else TM[:, 0]; me, up = [], []; b = HI['knuckle_half']-HI['d_fix']/2      # 구멍 뒤쪽 벽이 있는 폭의 절반
        for y in kn:
            n = ('W' if k == 'wing' else 'V')+str(1+sum(y > c for c in (W['cuts'][1:3] if k == 'wing' else [T['cut']])))+'_R'; q = rows(lambda dz: wall(n, np.asarray(mv['p'])+np.asarray(mv['axis'])*((y-y0)/Z[ax]+dz), mv['axis'], X, AFT), np.linspace(-b+.15, b-.15, 24)); me.append(round(float(q.mean(0).min()), 2)); up.append(round(float(q[:, [0, -1]].min()), 2))
        o[nm+' 마디'] = me; o[nm+' 마디 위아래'] = up
    r = W['recv']; X = np.array([1., 0, 0]); i = W['inner']; cap = lambda q: np.minimum(q, r['t']); ds = K.spar(500)-K.spar(400); A = np.radians(np.arange(0, 360, 6)+.3); half = {}
    for s in 'RL':      # 오른쪽, 왼쪽 따로
        m = np.array([1., np.sign(np.asarray(D['air'][f'W1_{s}'][0], float)[:, 1].mean()), 1.]); ci = lambda y: np.array([i['x'], y, i['z']])*m; co = lambda y: K.spar(y)*m
        a = cap(rows(lambda y: wall(f'W1_{s}', ci(y), [0, 1., 0], X, A360), np.arange(r['y']+.5, i['y1']+1, 1.))); q = rows(lambda y: bore(f'W1_{s}', ci(y), [0, 1., 0], X, A), np.arange(411.5, i['y1']+1, 3.))
        st = [(n, co(y), ds*m, X, A) for n, y0, y1 in ((f'W1_{s}', 413, 643), (f'W2_{s}', 648, 818), (f'W3_{s}', 823, 900)) for y in np.arange(y0, y1, 10.)]; b = [np.nanmedian(bore(*q_)) for q_ in st]
        half[s] = {'안쪽 스파 고리': a.mean(0).min(), '안쪽 스파 고리 최소': a.min(), '안쪽 구멍 반지름': np.nanmedian(q, 1).max(), '바깥 구멍 반지름': max(b), '바깥 구멍 살': min(np.median(wall(*q_)) for q_ in st), '바깥 구멍 살 최소': min(np.percentile(wall(*q_), 10) for q_ in st)}
    for k in half['R']: o[k] = round(float((max if '반지름' in k else min)(half['R'][k], half['L'][k])), 2); o[k+' R/L'] = [round(float(half[s][k]), 2) for s in 'RL']
    v = rows(lambda w: wall('V2_R', K.t2a([T['rod']['xR'], 0, w])[0], TM[:, 2], TM[:, 0], A360), np.arange(T['cut']+.5, T['rod']['w1']+1, 1.)); o['V2 봉 구멍'] = round(float(v.min()), 2); o['V2 봉 구멍 뿌리 쪽'] = round(float(v[0].min()), 2); return o
if __name__ == '__main__': [print(k, v) for k, v in measure().items()]
