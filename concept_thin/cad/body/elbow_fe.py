"""꺾쇠 B9 의 3차원 풀이 (정육면체 8점 요소, 관은 붙은 것으로 봄) -> out/elbow_fe.json.  GB=2.6 python ../runjob.py 13 elbow_fe.py 이름표 F|R 칸크기
하중 = 다리관에 발의 옆힘과 휨 (앞뒤 / 옆 두 방향), 가로관 안쪽 끝을 잡음. 다리관 끝면은 안 붙음 (두 칸 띄움). 응력은 2 mm 평균. 세기 PLA 20, 층 사이 11.4 (가정)"""
import legparts as LG; from body_lib import *; import scipy.sparse.linalg as sl, time, datetime; from scipy.ndimage import uniform_filter as uf; from matplotlib.path import Path as MP
HN = LG.Q['load']['foot_h']      # 발의 옆힘 N: 꺾인 점에서 휨 Mt 가 되도록 관 끝에 힘과 휨을 같이 줌
def solve(m, i, h, Mt):
    C, F_, u, L = LG.axis(i); M, _ = LG.frame(i); R = M[:, :3]; m = m.transform(np.c_[R.T, -R.T@C]); ul = R.T@u; T0 = LG.TU['leg_s0']; b = np.array(m.bounding_box())
    leg = cyl(ul*(T0+2.3*h), ul*52, 20.3)-cyl(ul*(T0-1), ul*53, 18.); bar = cyl((0, -60, 0), (0, 16, 0), 20.3)-cyl((0, -61, 0), (0, 17, 0), 14.); lo = np.minimum(b[:3], [-52, -60, -13])-h; lo[1] = -58; hi = np.maximum(b[3:], [12, 17, 16])+h; n = np.ceil((hi-lo)/h).astype(int); xs = [lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]
    def vox(q):
        o = np.zeros(n, bool); G = np.stack(np.meshgrid(xs[0], xs[1], indexing='ij'), -1).reshape(-1, 2)
        for k, z in enumerate(xs[2]): o[:, :, k] = (sum((MP(p).contains_points(G).astype(int) for p in q.slice(float(z)).to_polygons()), np.zeros(len(G), int)) % 2 == 1).reshape(n[0], n[1])
        return o
    V = np.zeros(n, np.int8); V[vox(m)] = 1; V[vox(leg)] = 2; V[vox(bar)] = 3; g = np.stack(np.meshgrid(*xs, indexing='ij'), -1); V[(V == 2) & (g@ul > 50)] = 0
    nu = .35; gp = np.array([-1, 1])/np.sqrt(3); cn = np.array([[a, b_, c] for a in (0, 1) for b_ in (0, 1) for c in (0, 1)]); sg = 2*cn-1; D = np.zeros((6, 6)); mu = 1/(2*(1+nu)); D[:3, :3] = nu/((1+nu)*(1-2*nu)); D[range(3), range(3)] += 2*mu; D[range(3, 6), range(3, 6)] = mu
    def Bm(x):
        B = np.zeros((6, 24))
        for a in range(8): s = sg[a]; q = 1+s*x; X, Y, Z = np.array([s[0]*q[1]*q[2], s[1]*q[0]*q[2], s[2]*q[0]*q[1]])/8*2/h; B[:, 3*a:3*a+3] = [[X, 0, 0], [0, Y, 0], [0, 0, Z], [Y, X, 0], [0, Z, Y], [Z, 0, X]]
        return B
    Ke = sum(Bm(np.array(p)).T@D@Bm(np.array(p)) for p in ((a, b_, c) for a in gp for b_ in gp for c in gp))*(h/2)**3; el = np.argwhere(V > 0); N1 = n+1; nid = lambda q: (q[..., 0]*N1[1]+q[..., 1])*N1[2]+q[..., 2]; un, con = np.unique(nid(el[:, None]+cn[None]), return_inverse=True); con = con.reshape(-1, 8); nn = len(un); ed = (3*con[:, :, None]+np.arange(3)).reshape(-1, 24); Ee = np.where(V[tuple(el.T)] == 1, 2700., 70000.); edf = ed.ravel()
    mul = lambda x: np.bincount(edf, ((x[ed]@Ke)*Ee[:, None]).ravel(), 3*nn); q = np.stack([un//(N1[1]*N1[2]), un//N1[2] % N1[1], un % N1[2]], -1)*h+lo; fr = np.flatnonzero(np.repeat(q[:, 1] > lo[1]+.1, 3)); dg = 1/np.bincount(edf, (Ee[:, None]*np.diag(Ke)).ravel(), 3*nn)[fr]
    def Kf(x): y = np.zeros(3*nn); y[fr] = x.ravel(); return mul(y)[fr]
    A = sl.LinearOperator((len(fr),)*2, Kf); Pc = sl.LinearOperator(A.shape, lambda x: dg*x.ravel()); c = g[tuple(el.T)]; en = np.unique(con[(V[tuple(el.T)] == 2) & (c@ul > 50-1.2*h)]); r = q[en]-np.outer(q[en]@ul, ul); e1 = np.array([0, 0, 1.]); O = {}
    for nm, e in (('앞뒤', e1), ('옆', np.cross(ul, e1))):
        w = r@e; f = np.zeros((nn, 3)); se = float((q[en]@ul).mean()); f[en] = np.outer(w/(w@w)*(Mt*1e3-HN*se), ul)-np.outer(np.full(len(en), HN/len(en)), e); t0 = time.time(); x, info = sl.cg(A, f.ravel()[fr], rtol=1e-5, maxiter=8000, M=Pc); assert info == 0; U = np.zeros(3*nn); U[fr] = x; k = Ee == 2700.; S = ((U[ed]@(D@Bm(np.zeros(3))).T)*Ee[:, None])[k]; idx = tuple(el[k].T); w3 = max(3, int(round(2.1/h)) | 1); wt = np.zeros(tuple(n)); wt[idx] = 1; wm = np.maximum(uf(wt, w3), 1e-9); av = []
        for j in range(6): z = np.zeros(tuple(n)); z[idx] = S[:, j]; av.append((uf(z, w3)/wm)[idx])
        T = np.zeros((k.sum(), 3, 3))
        for (a, b_), v in zip(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)), av): T[:, a, b_] = T[:, b_, a] = v
        p1 = np.linalg.eigvalsh(T)[:, 2]; o = {}
        for lab, v, lim in (('가장 센 당김', p1, 20.), ('층 사이 당김', av[2], 11.4), ('층 사이 미끄럼', np.hypot(av[4], av[5]), 11.4)): j = int(np.argmax(v)); o[lab] = dict(MPa=round(float(v[j]), 2), SF=round(lim/float(v[j]), 2), xyz=c[k][j].round(1).tolist(), s=round(float(c[k][j]@ul), 1), p99_9=round(float(np.percentile(v, 99.9)), 2))
        Tr = np.zeros((k.sum(), 3, 3))
        for j, (a, b_) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))): Tr[:, a, b_] = Tr[:, b_, a] = S[:, j]
        v = np.linalg.eigvalsh(Tr)[:, 2]; j = int(np.argmax(v)); o['칸 하나 (평균 전)'] = dict(MPa=round(float(v[j]), 2), SF=round(20/float(v[j]), 2), xyz=c[k][j].round(1).tolist(), s=round(float(c[k][j]@ul), 1))
        O[nm] = o; print(nm, round(time.time()-t0), 's', o, flush=True)
    return O
if __name__ == '__main__':
    tag, c, h = sys.argv[1], sys.argv[2], float(sys.argv[3]); i = 'FR'.index(c); Mt = LG.Q['load']['elbow']; f = OUT/'elbow_fe.json'; ov = {k: float(v) for k, v in (a.split('=') for a in sys.argv[4:])}; m = load('B9'+c)      # 뒤에 socket_D=33 처럼 적으면 그 모양으로 새로 만들어 풂
    if ov: LG.TU.update({k: v for k, v in ov.items() if k in LG.TU}); LG.Q['elbow'].update({k: v for k, v in ov.items() if k not in LG.TU}); m = LG.B9(i)
    r = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), M_Nm=Mt, cad_g=round(m.volume()*RHO, 1), shape=ov or '저장된 부품', res=solve(m, i, h, Mt)); print(tag, r['cad_g'], 'g'); J = json.load(open(f, encoding='utf8')) if f.exists() else {}; J[f'{tag} {c} {h:g}'] = r; json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
