"""저장된 몸통 마디 변위 -> 하중 기저마다의 응력 텐서 (센 자리 점만). 격자만 다시 만들고 풀지 않음. python study_s7/basis.py <pkl> 3 --var=카본다리 -> study_s7/basis.npz, basis_check.json"""
import sys, pathlib, json, pickle, gc, datetime, numpy as np; H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent/'tools')); PK = sys.argv.pop(1)
import fea_body as FB, fea_grid as Q, fea_core as C; from scipy.spatial import cKDTree
d = pickle.load(open(PK, 'rb')); X0 = d['X']; U = {k: d['page'][k][2].astype(np.float64) for k in d['names'] if '순간' not in k}; del d; gc.collect()
WP, WN = 1113.1/15.6, 203.6/3; c4 = lambda s: f'네 발 15.6 g + {s} 끌림 0.4 + 짐'; c7 = lambda s: f'참고 5 km/h 마찰 0.7 {s} (10.6 g) + 짐'; s4, a1, b1, x1 = '네 발 15.6 g 곧게 + 짐', '한 발 3 g + 옆 끌림 0.4 + 짐', '참고 한 발 먼저 3.1 g 마찰 0.7 옆 + 짐', '참고 한 발 먼저 3.1 g 마찰 0.7 앞으로 + 짐'
V4 = U[s4]/(15.6*WP); A, B = U[a1]/(3*WP), U[b1]/(3.1*WP); qa = .4*100.75/117.75; V1 = (.7*A-qa*B)/(.7-qa); N7 = 10.6*WP
F = dict(V1=V1, X1=(U[x1]/(3.1*WP)-V1)/-.7, Y1=(B-V1)/.7, V4=V4, Xa4=(U[c7('뒤로')]/N7-V4)/.7, Xf4=(U[c7('앞으로')]/N7-V4)/-.7, Y4=(U[c7('옆으로')]/N7-V4)/.7); NAME = ['V1', 'X1', 'Y1', 'V4', 'Xa4', 'Xf4', 'Y4', 'mV1', 'mX1', 'mY1']
g = FB.grid(3.); assert g.nn == len(X0) and np.abs(g.X-X0).max() < 1e-3, '격자가 풀 때와 다름'
pts = g.pts(); wm = g.skin & (g.cov > .6); jm = (g.cov > .6) & (g.tb == 0); ex = FB.excl(pts.reshape(-1, 3)).reshape(wm.shape); P = pts[wm].astype(np.float32); PJ = pts[jm]; near = (np.abs(PJ[:, 0]-FB.J12) < 24) | (np.abs(PJ[:, 0]-FB.J23) < 24); PJ = PJ[near].astype(np.float32); S = np.empty((7, len(P), 6), np.float32); SJ = np.empty((7, len(PJ), 6), np.float32)
for i, n in enumerate(NAME[:7]): s = g.stress(F[n]); S[i] = s[wm]; SJ[i] = s[jm][near]
RODS = np.array([FB.rodpull(g, F[n]) for n in NAME[:7]]); free = ~ex[wm]; tr = cKDTree(P); trJ = cKDTree(PJ); MS = np.array([1, 1, 1, -1, 1, -1.], np.float32); my = np.array([1, -1, 1.])
def avg(q, R, tree, Z):      # 기저 10개의 반지름 R 평균 텐서 (거울상 = -y 자리에서 읽음)
    q = np.atleast_2d(q).astype(float); o = np.empty((len(q), 10, 6), np.float32)
    for a, qq in ((0, q), (7, q*my)):
        dn, ne = tree.query(qq); L = tree.query_ball_point(qq, R, workers=2)
        for k, i in enumerate(L): i = i if len(i) else [ne[k]]; t = Z[:, i].mean(1); o[k, :7] = t if a == 0 else o[k, :7]; o[k, 7:] = t[:3]*MS if a else 0
    return o
def coef(f, qx, qy):      # 발 힘 (n, 4: 앞오 앞왼 뒤오 뒤왼) + 끌림비 (뒤 +, 오른쪽 +) -> 기저 무게 (n, 10)
    a, b, r, D = f[:, 0], f[:, 1], (f[:, 2]+f[:, 3])/2, (f[:, 2]-f[:, 3])/2; o = np.zeros((len(f), 10)); o[:, 0], o[:, 7], o[:, 3] = a-r+D, b-r-D, 4*r; o[:, 1], o[:, 8] = qx*(a-r+D), qx*(b-r-D); o[:, 4], o[:, 5] = 4*r*np.maximum(qx, 0), 4*r*np.minimum(qx, 0); o[:, 2], o[:, 9], o[:, 6] = qy*(a-r+D), qy*(-b+r+D), 4*r*qy; return o
n_ = 15.6*WP/4; SOL = {s4: ([n_]*4, 0, 0), c4('뒤로'): ([n_]*4, .4, 0), c4('앞으로'): ([n_]*4, -.4, 0), c4('옆'): ([n_]*4, 0, .4), c7('뒤로'): ([N7/4]*4, .7, 0), c7('앞으로'): ([N7/4]*4, -.7, 0), c7('옆으로'): ([N7/4]*4, 0, .7), a1: ([3*WP, 0, 0, 0], 0, .4), b1: ([3.1*WP, 0, 0, 0], 0, .7), x1: ([3.1*WP, 0, 0, 0], -.7, 0)}
if __name__ == '__main__':
    rng = np.random.default_rng(0); L = [coef(np.array([v[0]], float), v[1], v[2])[0] for v in SOL.values()]
    for sh in ((1, 1, 1, 1), (1, 1, 0, 0), (0, 0, 1, 1), (1, 0, 1, 0), (1, 0, 0, 0), (0, 0, 1, 0), (1, .5, .5, .2), (.5, .2, 1, .5)):
        for qx, qy in ((0, 0), (.3, 0), (-.3, 0), (0, .3), (0, -.3)): L.append(coef(np.array([sh], float)*100, qx, qy)[0])
    L = np.array(L, np.float32); o = {}; RES = json.load(open(H.parent/'results_2m/fea_body.json', encoding='utf8'))['칸 3.0 mm 고침: '+FB.VAR]['경우']; CHK = {}
    for rn, rf in FB.REG.items():
        m = np.where(free & rf(P))[0]; mir = cKDTree(P).query(P[m]*my)[1]; pk = {0: set(), 1: set()}
        for l in L:
            T = np.tensordot(l[:7], S[:, m], 1)+np.tensordot(l[7:], S[:3][:, mir], 1)*MS; v = C.measure(T, (1, 0, 0))
            for k in (0, 1):
                i = np.argsort(-v[k])[:400]; _, u = np.unique(np.floor(P[m[i]]/1.5), axis=0, return_index=True); pk[k].update(m[i[np.sort(u)[:60]]].tolist())
        for k, kn in ((0, '층 안'), (1, '층 사이')): q = P[sorted(pk[k])]; o[f'{rn}|{kn}'] = avg(q, 2., tr, S); o[f'{rn}|{kn}|p'] = q
        print(rn, len(m), [len(x) for x in pk.values()], flush=True)
    for nm, JJ, RG in (('이음 1-2', FB.J12, FB.ringpts('col1', -1e9)), ('이음 2-3', FB.J23, FB.ringpts('lip', FB.J23+.3))):
        xs = np.unique(PJ[:, 0].round(3)); xj = xs[np.abs(xs-JJ).argmin()]; Pq = PJ; dR, iR = cKDTree(RG[3]).query(Pq); b = (np.abs(Pq[:, 0]-xj) < .01) & ((((Pq-RG[3][iR])*RG[4][iR]).sum(1) > .1) | (dR > 4)); pt = Pq[b][::3]; o[f'{nm} 맞댄 면|접착'] = avg(pt, 3., trJ, SJ); o[f'{nm} 맞댄 면|접착|n'] = np.tile([1., 0, 0], (len(pt), 1)); kr = np.arange(0, len(RG[0]), max(1, len(RG[0])//2500)); o[f'{nm} 고리 면|접착'] = avg(RG[0][kr], 3., trJ, SJ); o[f'{nm} 고리 면|접착|n'] = RG[1][kr]; print(nm, len(pt), len(kr), flush=True)
    o['맞춤 봉'] = np.concatenate([RODS, RODS[:3][:, ::-1]]).astype(np.float32); o['봉 길이'] = min(FB.J23-FB.MV.J23['hx'][0], FB.MV.J23['hx'][1]-FB.J23)-.5
    def peak(key, l):
        T = np.einsum('b,nbs->ns', l, o[key])
        if key.endswith('접착'): return float(trac(T, o[key+'|n']).max())
        return float(C.measure(T, (1, 0, 0))[0 if key.endswith('층 안') else 1].max())
    def trac(T, n): M = np.empty((len(T), 3, 3)); [M.__setitem__((slice(None), a, b), T[:, k]) or M.__setitem__((slice(None), b, a), T[:, k]) for k, (a, b) in enumerate(C.VOI)]; t = np.einsum('kij,kj->ki', M, n); s = (t*n).sum(1); return s/2+np.hypot(s/2, np.linalg.norm(t-s[:, None]*n, axis=1))
    for key in [k for k in o if k.endswith(('층 안', '층 사이', '접착'))]:
        a, k = key.split('|'); CHK[key] = {}
        for (c, _), l in zip(SOL.items(), L): r = RES[c]; t = r['부위'][a][k]['MPa'] if a in r['부위'] else r['이음12_접착' if '1-2' in a else '이음23_접착'][a[7:]]['MPa']; CHK[key][c] = [round(peak(key, l), 2), t]
        print(key, len(o[key]), list(CHK[key].values()), flush=True)
    G_ = FB.VAR.replace('카본다리', ''); np.savez_compressed(H/f'basis{G_}.npz', **o); json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻='[겹쳐 되살린 값, 풀어서 얻은 값] MPa', 기저=NAME, 확인=CHK), open(H/f'basis{G_}_check.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
