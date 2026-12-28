"""옆판의 관통 핀 구멍 (x 241 Ø12.2, x 310 Ø8.2) 둘레 평면 풀이. 카본 직물 0/90 판 2 mm + 덧판. 핀 힘 1 N 을 코사인 누름으로 주고, 뿌리 핀 (286) 과 앞 스파 (207) 구멍 가장자리의 용수철이 받음.
python plate_hole.py [h=.35] [z2=73.73] [top=79.7: 바깥 덧판 뒤쪽 윗선] [d2=8.2]  -> out/plate_hole*.json. 가정: E 55, G 5 GPa, 판 안 힘만, 덧판은 완전히 붙음. 값 = 1 N 당 MPa, 구멍가에서 1 mm 까지 평균"""
import sys, json, datetime, pathlib, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, shapely, shapely.geometry as sg
H = pathlib.Path(__file__).resolve().parent; kv = dict(q.split('=') for q in sys.argv[1:]); h = float(kv.get('h', .35)); z2, d2 = float(kv.get('z2', 73.73)), float(kv.get('d2', 8.2)); top = float(kv.get('top', 76.3)); KL = json.load(open(H.parent/'iface.json', encoding='utf8'))['keel']
xs = np.arange(195, 343, h); zs = np.arange(56, 97, h); X, Z = np.meshgrid(xs[:-1]+h/2, zs[:-1]+h/2, indexing='ij'); inb = lambda b: (X > b['x'][0]) & (X < b['x'][1]) & (Z > b['z'][0]) & (Z < b['z'][1]); poly = shapely.contains_xy(sg.Polygon(KL['outline']), X, Z)
T = 2.*poly
for b in KL['doubler']: T += KL['doubler_t']*(inb(b) & poly)
T += KL['tail_doubler']['t']*(inb(KL['tail_doubler']) & poly); pd = KL['pin_doubler']; tl = dict(pd['tail'], z=[pd['tail']['z'][0], top]); T += pd['t']*((inb(pd) & poly & (X < 300)) | (inb(tl) & ((Z < 76.3) | poly)))
HO = [(207., 73.5, 20.4), (286., 73., 14.4), (241., 76.294, 12.2), (310., z2, d2)]+[(q['x'], q['z'], q['d']) for q in KL['holes'] if q['d'] < 4 and q['x'] > 220]
for x, z, d in HO: T[np.hypot(X-x, Z-z) < d/2] = 0
from scipy.ndimage import label; lb = label(T > 0)[0]; T[lb != np.bincount(lb[T > 0]).argmax()] = 0
C2 = np.array([[55e3, .05*55e3, 0], [.05*55e3, 55e3, 0], [0, 0, 5e3*.9975]])/.9975; s4 = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float); Ku, Ka, Kb = np.zeros((8, 8)), np.zeros((8, 4)), np.zeros((4, 4)); g = 3**-.5
def B_(a, b):
    dn = np.stack([s4[:, 0]*(1+b*s4[:, 1]), s4[:, 1]*(1+a*s4[:, 0])], 1)/4*2/h; B = np.zeros((3, 8)); B[0, 0::2] = B[2, 1::2] = dn[:, 0]; B[1, 1::2] = B[2, 0::2] = dn[:, 1]; return B
for a in (-g, g):
    for b in (-g, g): B = B_(a, b); u_, v_ = -4*a/h, -4*b/h; A = np.array([[u_, 0, 0, 0], [0, 0, 0, v_], [0, u_, v_, 0]]); w = h*h/4; Ku += B.T@C2@B*w; Ka += B.T@C2@A*w; Kb += A.T@C2@A*w
Ke = Ku-Ka@np.linalg.inv(Kb)@Ka.T; I, J = np.nonzero(T); m = len(zs); n = np.stack([(I+a)*m+J+b for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))], 1); un, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 4); P = np.c_[xs[un//m], zs[un % m]]; N = len(un); D = np.stack([2*n, 2*n+1], 2).reshape(-1, 8)
K = sp.coo_matrix(((Ke[None]*T[I, J][:, None, None]).ravel(), (np.repeat(D, 8, 1).ravel(), np.tile(D, (1, 8)).ravel())), (2*N, 2*N)).tocsr(); cnt = np.bincount(n.ravel(), minlength=N); edge = cnt < 4; k = np.zeros(2*N)
for x, z, d in HO[:2]: q = np.nonzero(edge & (np.hypot(P[:, 0]-x, P[:, 1]-z) < d/2+1.5*h))[0]; k[2*q] = k[2*q+1] = 1e5/len(q)
lu = sl.splu((K+sp.diags(k)).tocsc()); Bc = B_(0, 0); out = {}
for x, z, d in HO[2:4]:
    q = np.nonzero(edge & (np.hypot(P[:, 0]-x, P[:, 1]-z) < d/2+1.5*h))[0]; a = np.arctan2(P[q, 1]-z, P[q, 0]-x); c = np.c_[X[I, J], Z[I, J]]; rr = np.hypot(c[:, 0]-x, c[:, 1]-z)-d/2; an = np.degrees(np.arctan2(c[:, 1]-z, c[:, 0]-x))//10; mt = np.bincount(n.ravel(), np.repeat(T[I, J], 4), N)[q]
    for nm, dr in (('위', (0, 1)), ('아래', (0, -1)), ('뒤', (1, 0)), ('앞', (-1, 0))):
        p = np.maximum(np.cos(a)*dr[0]+np.sin(a)*dr[1], 0)*mt; f = np.zeros(2*N); f[2*q] = p*np.cos(a); f[2*q+1] = p*np.sin(a); f /= abs(f[2*q].sum()*dr[0]+f[2*q+1].sum()*dr[1]); u = lu.solve(f); s = u[D]@Bc.T@C2; best = [0, 0, 0]
        for w in np.unique(an[rr < 1.2]):
            e = (an == w) & (rr < 1.) & (rr > -.5*h)
            if e.sum() < 2: continue
            v = np.abs(s[e].mean(0)); best = [max(best[0], (v[0], w*10+5)) if best[0] else (v[0], w*10+5), max(best[1], (v[1], w*10+5)) if best[1] else (v[1], w*10+5), max(best[2], (v[2], w*10+5)) if best[2] else (v[2], w*10+5)]
        out[f'x{x:g} {nm}'] = {k_: [round(float(b[0]), 4), float(b[1])] for k_, b in zip(('길이', '높이', '전단'), best)}; print(f'x{x:g} {nm}', out[f'x{x:g} {nm}'], flush=True)
(H/f"out/plate_hole{'_'+'_'.join(sys.argv[1:]) if sys.argv[1:] else ''}.json").write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), args=sys.argv[1:], unit='1 N 당 MPa, [값, 각도 (0 = 뒤, 90 = 위)]', rows=out), ensure_ascii=False, indent=1), encoding='utf8')
