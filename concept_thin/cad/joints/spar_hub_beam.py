"""안쪽 스파 - 날개 - 허브 구멍 접촉 (spar_beam.py 의 두 보 + 허브는 입체 풀이의 무름) -> out/spar_hub.json. python spar_hub_beam.py
허브 구멍 y 381~411 은 spar_hub3d.py 의 띠 무름 (요소 0.6, 0.4 mm 둘 다), 다른 곳은 단면 풀이 무름 (spar_ring.json), 리브 y 115 는 단단. 모두 밀기만, 풀 없음.
구멍 반지름 틈 0.2 ±0.05, PLA 굳기 ±25 %, 하중 위·아래, 힘 두 가지: 보가 셈한 것과, 붐 휨 짝힘까지 더한 옛 표의 251 N 으로 늘린 것."""
from spar_beam import *; from spar_beam import beam, EIw, EIS, P as P0; import itertools
SR = json.load(open(HERE/'out/spar_ring.json', encoding='utf8'))['rows']; WS = json.load(open(HERE/'params.json', encoding='utf8'))['wing']; RV, W3 = WS['spar_relief'], WS['spar_wall4']      # 이음 y 155 둘레는 구멍을 넓혀 안 닿게, 바깥쪽 닿는 구간은 벽 네 줄
def near(y, ds): q = [k for k in SR if k['part'] in ('C1F_R', 'C2_R') and k['RD'] in ds]; m = min(abs(k['y']-y) for k in q); q = [k for k in q if abs(k['y']-y) == m]; return 1/max(k['c1'] for k in q), max(k['s1'] for k in q)      # 굳기, 1 N/mm 마다 MPa
zone = lambda y: near(y, (25.4, 24.6)) if (116 <= y <= 120 or 151 <= y <= 160 or 299 <= y <= 321 or 345 <= y <= 355) else near(y, (23.8,)) if W3[0] <= y <= W3[1] else near(y, (22.3,))
yw = np.arange(111, 411.1, 1.); ys = np.arange(31, 411.1, 1.); o_ = 80; ns, nw = len(ys), len(yw); EW = np.interp(yw+.5, np.linspace(111, 410, 12), [EIw(y) for y in np.linspace(111, 410, 12)]); Ks, Kw = beam(ns, 1., np.full(ns, EIS)), beam(nw, 1., EW)
KZ = np.array([np.nan if y > 381 else 2e4 if abs(y-115) < 1.01 else zone(y)[0] for y in yw]); S1 = np.array([0 if y > 381 or abs(y-115) < 1.01 else zone(y)[1] for y in yw]); RG = np.where((yw >= RV[0]) & (yw <= RV[1]), RV[2]/2, 0.); mid = np.nonzero(yw < 381)[0]
def solve(Z, sgn, g, A, end, comp, mult=1.):
    """sgn +1 = 날개가 스파를 위로 밂 = 스파가 구멍 밑면을 누름 (d). A = 구멍 끝 벌어짐 (반지름), end 'in' y 382 쪽 / 'out' y 411 쪽"""
    Y = Z['Yc']; C_ = Z['C'+('d' if sgn > 0 else 'u')]*comp; nb = len(Y); s = np.clip((411-Y)/29, 0, 1) if end == 'in' else np.clip((Y-382)/29, 0, 1); G = g+A*s; N = 2*(ns+nw); K0 = np.zeros((N, N)); K0[:2*ns, :2*ns] = Ks; K0[2*ns:, 2*ns:] = Kw; K0[0, 0] += 1e7; K0[1, 1] += 1e10; f = np.zeros(N); f[2*ns+2*280] = P0*mult; f[-1] = MO*mult
    W = np.zeros((nb, N))
    for j, c in enumerate(Y): q = np.nonzero(abs(yw-c) <= 1.51)[0]; W[j, 2*ns+2*q] = 1/len(q); W[j, 2*(q+o_)] = -1/len(q)
    cm = np.zeros(nw, int); cm[4] = 1; cb = np.zeros(nb, int); cb[-1] = 1
    for it in range(300):
        K = K0+1e-6*np.eye(N); b = f.copy()
        for i in np.nonzero(cm)[0]:
            a, t = 2*ns+2*i, 2*(i+o_); q = KZ[i]/comp; K[a, a] += q; K[t, t] += q; K[a, t] -= q; K[t, a] -= q; b[a] += q*cm[i]*(g+RG[i]); b[t] -= q*cm[i]*(g+RG[i])
        J_ = np.nonzero(cb)[0]
        if len(J_): S = np.linalg.inv(C_[np.ix_(J_, J_)]); K += W[J_].T@S@W[J_]; b += W[J_].T@S@(cb[J_]*G[J_])
        u = np.linalg.solve(K, b); d = u[2*ns::2]-u[2*o_:2*o_+2*nw:2]; nm = cm*0; nm[mid] = np.where(d[mid] > g+RG[mid]+1e-9, 1, np.where(d[mid] < -g-RG[mid]-1e-9, -1, 0)); r = np.zeros(nb)
        if len(J_): r[J_] = S@(W[J_]@u-cb[J_]*G[J_])
        pen = W@u-C_@r; nb_ = np.where(cb != 0, np.where(r*cb > -1e-6, cb, 0), np.where(pen > G+1e-9, 1, np.where(pen < -G-1e-9, -1, 0)))
        if (nm == cm).all() and (nb_ == cb).all(): break
        if it > 40: m = np.zeros(nw, bool); m[it % 3::3] = 1; nm = np.where(m, nm, cm)
        cm, cb = nm, nb_
    return r, u, it
def stress(Z, r, sgn, rmin=11.):      # r > 0 이면 날개가 위로 -> 스파가 밑면 (d) 을 누름
    a, b = np.maximum(r, 0), np.maximum(-r, 0); s = np.tensordot(a, Z['Sd'], 1)+np.tensordot(b, Z['Su'], 1); M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; e = np.abs(np.linalg.eigvalsh(M)).max(1); P = Z['P']; k = (P[:, 3] > rmin) & (P[:, 1] > 378) & (abs(P[:, 0]-207) < 24); i = int(np.argmax(e*k)); return float(e[i]), P[i].round(1).tolist()
if __name__ == '__main__':
    o = []; F_ = {h: dict(np.load(HERE/f'out/spar_hub_{h}.npz')) for h in ('0.6', '0.4') if (HERE/f'out/spar_hub_{h}.npz').exists()}
    for h, Z in F_.items():
        for A, end in ((0, 'in'), (.13, 'out'), (.18, 'out'), (.23, 'out')):
            R = []
            for sgn, g, c in itertools.product((1, -1), (.15, .25), (.8, 1/.75)):
                if sgn < 0: Zz = dict(Z, Cu=Z['Cd'], Cd=Z['Cu'], Su=Z['Sd'], Sd=Z['Su'])
                else: Zz = Z
                r, u, it = solve(Zz, 1, g, A, end, c); s, at = stress(Zz, r, 1); s_in = stress(Zz, r, 1, 0.); n = abs(r.sum()); dd = u[2*ns::2]-u[2*o_:2*o_+2*nw:2]; pm = np.where(np.isnan(KZ), 0, np.nan_to_num(KZ))/c*np.sign(dd)*np.maximum(abs(dd)-g-RG, 0); im = int(np.argmax(abs(pm)*(abs(yw-115) > 1.5))); R.append(dict(rib_N=round(float(pm[abs(yw-115) < 1.5].sum()), 1), mid_peak=round(float(pm[im]), 2), mid_y=float(yw[im]), mid_sf=round(float(20/max((abs(pm)*S1).max(), 1e-6)), 2), mid=[(a_, b_, round(float(pm[(yw >= a_) & (yw < b_)].sum()), 1), round(float(abs(pm[(yw >= a_) & (yw < b_)]).max()), 2)) for a_, b_ in ((116, 121), (121, 151), (151, 161), (161, 299), (299, 322), (322, 345), (345, 356), (356, 381))], h=h, flare=A, end=end, dir=sgn, gap=g, comp=round(c, 2), N=round(float(r.sum()), 1), bands=r.round(1).tolist(), peak=round(float(abs(r).max()/3), 1), MPa=round(s, 1), at=at, sf=round(20/s, 2), sf251=round(20/s*n/251, 2), all_MPa=round(s_in[0], 1), all_at=s_in[1], bearing=round(float(abs(r).max()/3/20), 2), it=it))
            o += R; w = min(R, key=lambda q: q['sf']); print('h', h, '벌어짐', A, end, '| 가장 나쁜 SF', w['sf'], '251 N 으로', min(q['sf251'] for q in R), '모든 칸 MPa', max((q['all_MPa'], q['all_at']) for q in R), '가운데 SF', min(q['mid_sf'] for q in R), max(((q['mid_peak'], q['mid_y'], q['mid']) for q in R), key=lambda k: k[0]), flush=True)
    (HERE/'out/spar_hub.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=o), ensure_ascii=False, indent=1, default=float), encoding='utf8')
