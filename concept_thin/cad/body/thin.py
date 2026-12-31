"""가장 얇은 곳 찾기 (모든 방향): 부품을 0.1 mm 칸으로 채우고, 지름 0.8 공이 못 들어가는 살을 모음 -> out/thin.json
  python thin.py 부품 [부품 ...] [--칸 x0 x1 y0 y1 z0 z1]
목: 그 자리의 맞은편 두 쪽이 모두 3 mm 안에서 두꺼운 살에 닿음 (힘이 지나는 자리, 0.4 mm2 넘는 것). 판: 그보다 넓은 얇은 살 (4 mm2 넘는 것). 가장자리의 뾰족한 끝은 안 셈.
칸 때문에 두께는 +-0.1 만큼 흐림: 0.85 까지 걸릴 수 있음. walls.py 의 한 방향 광선이 B1 의 0.3 mm 목을 놓쳐서 만듦 (2026-12-31)."""
import sys, json, time, datetime, numpy as np; from body_lib import *; from scipy import ndimage as nd
H_, D_, PAD = .1, .8, 25; TL = 200      # 칸, 문턱, 겹침 (칸 수), 토막 (칸 수)
DIRS = np.array([(a, b, c) for a in (0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if (a, b, c) > (0, 0, 0)])
def raster(c, ys, zs):      # 자른 단면을 칸 가운데에서 안팎으로 (줄마다 지나는 변의 수를 셈)
    A = np.zeros((len(ys), len(zs)+1), np.int32)
    for p in c.to_polygons():
        q = np.roll(p, -1, 0); lo, hi = np.minimum(p[:, 0], q[:, 0]), np.maximum(p[:, 0], q[:, 0]); a, b = np.searchsorted(ys, lo), np.searchsorted(ys, hi); n = b-a; k = np.repeat(np.arange(len(p)), n)
        if not len(k): continue
        i = np.arange(n.sum())-np.repeat(np.cumsum(n)-n, n)+np.repeat(a, n); z = p[k, 1]+(ys[i]-p[k, 0])*(q[k, 1]-p[k, 1])/(q[k, 0]-p[k, 0]); np.add.at(A, (i, np.searchsorted(zs, z)), np.where(q[k, 0] > p[k, 0], 1, -1))
    return np.cumsum(A, 1)[:, :-1] != 0
def dist2(bg):      # 가장 가까운 bg 칸까지 거리의 제곱 (칸 단위, 6 칸까지만 맞음. 빠르게)
    D = np.where(bg, 0, 200).astype(np.uint8)
    for ax in range(3):
        N = D.copy(); n = D.shape[ax]
        for k in range(1, min(7, n)):
            a, b = [slice(None)]*3, [slice(None)]*3; a[ax], b[ax] = slice(k, None), slice(None, n-k); a, b = tuple(a), tuple(b); np.minimum(N[a], D[b]+np.uint8(k*k), out=N[a]); np.minimum(N[b], D[a]+np.uint8(k*k), out=N[b])
        D = N
    return D
def scan(n, win=None):
    m = load(n); b = np.array(m.bounding_box()); w = np.array(win or [b[0], b[3], b[1], b[4], b[2], b[5]], float); X, Y, Z = (np.arange(w[i]-.3+.0503, w[i+1]+.3, H_) for i in (0, 2, 4)); mm = m.transform(np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, 0]])); out = []; t0 = time.time()
    for x0 in range(0, len(X), TL):
        a, z_ = max(0, x0-PAD), min(len(X), x0+TL+PAD); G = np.stack([raster(mm.slice(float(x)), Y, Z) for x in X[a:z_]])
        for y0 in range(0, len(Y), TL):
            for k0 in range(0, len(Z), TL):
                c0 = (a, max(0, y0-PAD), max(0, k0-PAD)); S = G[:, c0[1]:y0+TL+PAD, c0[2]:k0+TL+PAD].copy()
                if not S.any(): continue
                e2 = dist2(~S); K_ = e2 > ((D_/2+.02)/H_)**2; O = (dist2(K_) < ((D_/2+.13)/H_)**2) & S; R = S & ~O; I = np.argwhere(R)
                if not len(I): continue
                far = np.zeros(len(I), bool); st = np.array(S.strides)//S.itemsize; Sp, Op = S.ravel(), O.ravel(); f = I@st; lim = np.array(S.shape)
                for d in DIRS:      # 두 맞은편이 모두 (살 안으로 3 mm 안에서) 두꺼운 살에 닿는가
                    ok = []
                    for s in (1, -1):
                        hit = np.zeros(len(I), bool); al = ~far
                        for k in range(1, int(3/H_/np.linalg.norm(d))+1):
                            q = I[al]+s*k*d; w_ = np.flatnonzero(al); g_ = ((q >= 0) & (q < lim)).all(1); al[w_[~g_]] = False; w_ = w_[g_]; r_ = q[g_]@st; h_ = Op[r_]; hit[w_[h_]] = True; al[w_[h_]] = False; al[w_[~h_ & ~Sp[r_]]] = False
                            if not al.any(): break
                        ok.append(hit)
                    far |= ok[0] & ok[1]
                B_ = np.zeros(S.shape, bool); B_[tuple(I[far].T)] = True; e = np.sqrt(e2)*H_; ridge = e2 >= nd.maximum_filter(e2, 3)
                for kind, M in (('목', B_), ('판', R & ~nd.binary_dilation(B_, np.ones((3, 3, 3)), 2))):
                    L, N = nd.label(M, np.ones((3, 3, 3))); sz = np.bincount(L.ravel(), minlength=N+1)
                    for j, sl in enumerate(nd.find_objects(L), 1):
                        T = L[sl] == j; z = 2*e[sl][T & ridge[sl]]; th = float(np.percentile(z, 25)) if len(z) else .1; ar = sz[j]*H_**3/max(th, .1)
                        if ar < (.4 if kind == '목' else 4) or (kind == '판' and max(s.stop-s.start for s in sl) > 6*ar/(max(s.stop-s.start for s in sl)*H_)/H_): continue
                        c = np.array([(s.start+s.stop)/2 for s in sl])+c0
                        if not all(o <= q < o+TL for q, o in zip(c, (x0, y0, k0))): continue
                        out.append(dict(kind=kind, lo=[round(float(A_[o+s.start]), 1) for A_, o, s in zip((X, Y, Z), c0, sl)], hi=[round(float(A_[o+s.stop-1]), 1) for A_, o, s in zip((X, Y, Z), c0, sl)], t=round(th, 2), mm2=round(float(ar), 1)))
        print(f'{n} x {X[x0]:.0f}~ {len(out)} {time.time()-t0:.0f}s', flush=True)
    return sorted(out, key=lambda q: (q['kind'] != '목', -q['mm2']))
if __name__ == '__main__':
    a = sys.argv[1:]; win = None
    if '--칸' in a: i = a.index('--칸'); win = [float(q) for q in a[i+1:i+7]]; a = a[:i]
    F_ = OUT/'thin.json'; J = json.load(open(F_, encoding='utf8')) if F_.exists() else {}
    for n in a:
        r = scan(n, win); print('##', n, '목', sum(q['kind'] == '목' for q in r), '판', sum(q['kind'] == '판' for q in r)); [print('  ', q) for q in r[:40]]
        if not win: J[n] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), g=round(load(n).volume()*RHO, 3), rows=r); json.dump(J, open(F_, 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1)
