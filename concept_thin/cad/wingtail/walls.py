"""만든 형상 (out/air.pkl) 에서 구멍 둘레 살을 다시 잰다. strength.py 가 쓰는 값이 잰 값보다 두꺼우면 거기서 실패한다. python walls.py"""
import json, pathlib, pickle, numpy as np, make_wingtail as K
HERE = pathlib.Path(__file__).resolve().parent; D = pickle.load(open(HERE/'out/air.pkl', 'rb')); C = K.C; W, T, HI = C['wing'], C['tail'], C['hinge']; TM = np.asarray(K.TM)[:, :3]
A360 = np.radians(np.arange(0, 360, 3)+.3); AFT = np.radians(np.arange(-90, 91, 6)+.3)
def wall(name, p, ax, X, ang):      # 구멍 축의 점 p 에서 각 방향으로 나갈 때 첫 재료의 두께 (없으면 0)
    v, f = D['air'][name]; t = np.asarray(v, float)[np.asarray(f)]; ax = np.asarray(ax, float); ax = ax/np.linalg.norm(ax); s = (t-p)@ax; t = t[(s.min(1) <= 0) & (s.max(1) >= 0)]; X = X-ax*(X@ax); X /= np.linalg.norm(X); Y = np.cross(ax, X); q = np.stack([(t-p)@X, (t-p)@Y, (t-p)@ax], -1)
    w = np.roll(q, -1, 1); c = (q[..., 2] > 0) != (w[..., 2] > 0); g = c.sum(1) == 2; q, w, c = q[g], w[g], c[g]; k = q[..., 2]/np.where(c, q[..., 2]-w[..., 2], 1); seg = (q+(w-q)*k[..., None])[c][:, :2].reshape(-1, 2, 2); out = []
    for a in ang:
        d = np.array([np.cos(a), np.sin(a)]); h, l = seg@np.array([-d[1], d[0]]), seg@d; m = (h[:, 0] > 0) != (h[:, 1] > 0); h, l = h[m], l[m]; r = l[:, 0]+(l[:, 1]-l[:, 0])*h[:, 0]/(h[:, 0]-h[:, 1]); r = np.sort(r[r > 0]); out.append(r[1]-r[0] if len(r) > 1 else 0.)
    return np.array(out)
def rows(fn, zs): return np.array([fn(z) for z in zs])
def measure():
    M = json.load(open(HERE/'out/meta.json', encoding='utf8')); o = {}
    for k, nm, kn, y0, ax in (('wing', '에일러론', W['knuckles'], 560, 1), ('tail', '러더베이터', T['knuckles'], 48, 2)):
        mv = D['move'][k]; h = np.array(M[k]['hinge']); Z = (h[1]-h[0])/np.linalg.norm(h[1]-h[0]); X = np.array([1., 0, 0]) if k == 'wing' else TM[:, 0]; me, up = [], []; b = HI['knuckle_half']-HI['d_fix']/2      # 구멍 뒤쪽 벽이 있는 폭의 절반
        for y in kn:
            n = ('W' if k == 'wing' else 'V')+str(1+sum(y > c for c in (W['cuts'][1:3] if k == 'wing' else [T['cut']])))+'_R'; q = rows(lambda dz: wall(n, np.asarray(mv['p'])+np.asarray(mv['axis'])*((y-y0)/Z[ax]+dz), mv['axis'], X, AFT), np.linspace(-b+.15, b-.15, 24)); me.append(round(float(q.mean(0).min()), 2)); up.append(round(float(q[:, [0, -1]].min()), 2))
        o[nm+' 마디'] = me; o[nm+' 마디 위아래'] = up
    r = W['recv']; ys = np.arange(r['y']+.5, K.W['inner']['y1']+1, 1.); i = W['inner']; cap = lambda q: np.minimum(q, r['t']); ds = K.spar(500)-K.spar(400); X = np.array([1., 0, 0])
    a = cap(rows(lambda y: wall('W1_R', np.array([i['x'], y, i['z']]), [0, 1., 0], X, A360), ys)); b = cap(rows(lambda y: wall('W1_R', K.spar(y), ds, X, A360), np.arange(r['y']+.5, r['y']+r['L'], 1.)))
    o['안쪽 스파 고리'] = round(float(a.mean(0).min()), 2); o['안쪽 스파 고리 최소'] = round(float(a.min()), 2); o['바깥 스파 고리'] = round(float(b.mean(0).min()), 2)
    v = rows(lambda w: wall('V2_R', K.t2a([T['rod']['xR'], 0, w])[0], TM[:, 2], TM[:, 0], A360), np.arange(T['cut']+.5, T['rod']['w1']+1, 1.)); o['V2 봉 구멍'] = round(float(v.min()), 2); o['V2 봉 구멍 뿌리 쪽'] = round(float(v[0].min()), 2); return o
if __name__ == '__main__': [print(k, v) for k, v in measure().items()]
