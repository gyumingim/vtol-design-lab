"""C6 (V 꼬리 가운데 블록) 을 비행기 좌표 격자로 풂. 좌우 V 판 봉 소켓을 카본 판 (가셋) 두 장이 이을 때 -> out/c6_gusset.json. python c6_gusset.py h 이름=값 ...
오른쪽 반만 풀고 가른 면 (y 0) 에 대칭 (S: 두 판이 같은 쪽으로 휨) / 반대칭 (A: 서로 반대로) 조건을 줌. 한쪽만 미는 하중 = (S+A)/2.
살 = STEP 안쪽에서 겉벽 한 줄 0.45 + 꽉 채운 덩어리. 자이로이드는 안 셈. 층은 y 로 쌓이므로 층 사이 당김 = y 방향 응력. 봉은 탄성 보, 틈 0.15/0.25, 밀기만. 관에 붙은 면은 땅.
하중: 비행 100 km/h CL 0.8 = 16.2 N, w 48 에서 2.42 N·m (cad/wingtail/strength.json) / 착지 3.6 km/h 3.4 N·m (layout.json) / 손 50 N 을 w 167 에"""
import os, sys; [os.environ.setdefault(a, '1') for a in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS')]
from spar_hub3d import *; from hub_ring_fe import C6 as TM_; from scipy.ndimage import distance_transform_edt as edt, label, binary_erosion, generate_binary_structure as gs; from scipy.spatial import cKDTree; from scipy.optimize import nnls
A = sys.argv[1:]; kv = dict(a.split('=') for a in A if '=' in a); h = float(A[0]); hx = .5; q_ = lambda k, d: float(kv.get(k, d)); XR = 910.; EIr = 53700*np.pi/64*(10**4-8**4); ECF = 45e3
TB = .4      # 가른 면의 바닥 층 2 x 0.2
tp, xi, wa, wb, vs = q_('t', 1), q_('xi', 6), q_('wa', 14), q_('wb', 36), q_('vs', 7.2); P_ = C['pod']; tag = (f"gl{q_('gl', 0):g}_" if q_('gl', 0) else '')+f'h{h:g}_t{tp:g}_xi{xi:g}_wa{wa:g}_wb{wb:g}_vs{vs:g}_sl{P_['gusset']['ring_L']:g}_{P_['gusset']['rodA'][1]:g}_{P_['gusset']['front_r']:g}_{P_['gusset']['ring']:g}_{P_['gusset']['ring_in']:g}_{P_['gusset']['rodB'][0]:g}_{P_['gusset']['top'][0]:g}'+(f"_inf{q_('inf', 0):g}" if q_('inf', 0) else '')
m2 = load('C6_R'); e = (np.arange(872, 948.1, hx), np.arange(0, 52.1, h), np.arange(28, 94.1, h)); ax = [q[:-1]+np.diff(q)/2 for q in e]; Yg, Zg = np.meshgrid(ax[1], ax[2], indexing='ij')
P_ = C['pod']; I0 = np.zeros([len(a) for a in ax], bool)
for i, x in enumerate(ax[0]): S = cut(m2, float(x)+.013); I0[i] = shapely.contains_xy(S, Yg, Zg)
X, Y, Z = np.meshgrid(*ax, indexing='ij'); W = (np.stack([X, Y, Z], -1)-TM_[:, 3])@TM_[:, :3]; px, v, w = W[..., 0]-XR, W[..., 1], W[..., 2]; r = np.hypot(px, v); del W
import make_pod as MP; PL = np.zeros_like(I0)      # 판 = make_pod.py 의 홈 (한 칸 0.5 x 2), 겉면에서 0.2 안
for fr in (True, False):
    if not tp: break
    p_ = np.c_[X.ravel(), Y.ravel(), Z.ravel()]; po = shapely.Polygon(MP.gus(fr)); po = po-shapely.Point(0, MP.wire_z(903.2)).buffer(P_['wire_d']/2+.4) if fr else po; k = np.nonzero(((px*(-1 if fr else 1) > xi) & (px*(-1 if fr else 1) < xi+1.05) & (w < 47.2)).ravel() & np.broadcast_to(shapely.contains_xy(po, Yg, Zg)[None], X.shape).ravel())[0]; f_ = MP.J.f_pod(p_[k], MP.T)-MP.bump(p_[k]); PL.ravel()[k[f_ < -.2]] = True; I0 |= PL
SL = (r > 5.) & (r < 6.02) & (w > 5.5) & (w < 48.3) & (Y > 0); GL = (r >= 6.02) & (r < 6.3) & (w > 5.5) & (w < 48.3) & ~PL; PL &= ~SL; I0 |= SL | GL      # 카본 덧관 12/10 (한 결 E 20 GPa 로 낮춰 봄: 둘레 방향이 무름), 그 둘레 에폭시
I1 = I0 & ~PL & ~SL; SK = I1 & ~binary_erosion(np.pad(I1, ((1, 1), (1, 1), (1, 1)), mode='edge'), gs(3, 2))[1:-1, 1:-1, 1:-1]
ZT = np.array([G.tube_z(x) for x in ax[0]])[:, None, None]; RT = np.hypot(Y, Z-ZT); BT = I1 & (Y < h*1.01); so = I1 & GL; so |= I1 & (X > 895-P_['gusset']['ring_L']) & (X < 903.8) & (RT < P_['gusset']['ring']) & ((X < 895.9) | (RT > P_['gusset']['ring_in']))
tb = P_['gusset']['top']; so |= I1 & (X > 895.9) & (X < 903.8) & (Y < tb[0]) & (Z > tb[1]) & (Z < tb[2]) & (RT > P_['gusset']['ring_in'])
for ra in (P_['gusset']['rodA'], P_['gusset']['rodB']): so |= I1 & (abs(px) < 6.2) & (abs(v) < ra[2]) & (w > ra[0]) & (w < ra[1])
so |= I1 & (np.hypot(px, w-16) < 4.4) & (abs(v) < 18)
E_ = np.where(SL, 20000/2700, np.where(PL, ECF/2700, np.where(so, 1., np.where(SK, .45/h, np.where(BT, min(1., TB/h), np.where(I1, q_('inf', 0), 0))))))*(r > 5.); V = E_ > 0; print('꼬리관 물린 칸', int((V & (X < 895) & (np.hypot(Y, Z-51.4) < 15.2)).sum())); lb = label(V)[0]; V = lb == np.bincount(lb[(r < 7) & V]).argmax(); I, J_, K_ = np.nonzero(V); em = E_[I, J_, K_]; isP = PL[I, J_, K_]; isS = SL[I, J_, K_]; em0 = em.copy(); gl = q_('gl', 0)      # gl = 풀 두께 mm (E 1000 으로 무르게): 판 옆 칸, 덧관 둘레 칸, 꼬리관 둘레 칸을 풀과 이어진 용수철로
if gl:
    P0 = np.pad(PL, 1); nb_ = (P0[:-2, 1:-1, 1:-1] | P0[2:, 1:-1, 1:-1])[I, J_, K_] & ~isP; rt = np.hypot(ax[1][J_], ax[2][K_]-np.array([G.tube_z(q) for q in ax[0]])[I]); nr_ = GL[I, J_, K_] & ~isP | (rt < 15.2+h) & (ax[0][I] < P_['x_tube_end']+hx) & ~isP & ~isS; em[nb_] /= 1+gl/hx*(em[nb_]*2.7-1); em[nr_] /= 1+gl/h*np.maximum(em[nr_]*2.7-1, 0)
g_pl = float(PL.sum())*hx*h*h*1.55e-3*2; g_so = float((so & ~SK & V).sum())*hx*h*h*1.24e-3*2; print('칸', len(I), '카본 판 g (좌우 다)', round(g_pl, 2), '꽉 채운 살 g', round(g_so, 2), flush=True)
i_ = int(np.argmin(abs(ax[0]-(XR+xi+.3)))); print('판 넓이 mm2 (반쪽)', round(PL[i_].sum()*h*h), 'y 0 에서 z', ax[2][PL[i_][0]].round(1)[[0, -1]] if PL[i_][0].any() else None, 'w 별 높이', [(w_, round(float(((abs(w[i_]-w_) < .5) & PL[i_]).sum()*h*h), 1)) for w_ in (2, 8, 15, 25, 35, 45)], flush=True)
if 'geo' in A:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; f, a = plt.subplots(1, 4, figsize=(22, 7)); L_ = np.where(PL | SL, 4, np.where(so & V, 3, np.where(SK & V, 2, np.where(I0, 1, 0))))
    for q, x in zip(a, (900, XR+.2, XR+xi+.3, XR+xi+tp+.4)): i = int(np.argmin(abs(ax[0]-x))); q.imshow(L_[i].T, origin='lower', extent=(e[1][0], e[1][-1], e[2][0], e[2][-1]), cmap='viridis', vmin=0, vmax=4); q.set_title(f'x {ax[0][i]:.1f}')
    plt.savefig(kv.get('png', 'out/c6_geo.png'), dpi=60); sys.exit()
S = [len(a) for a in e]; n = np.stack([((I+a)*S[1]+J_+b)*S[2]+K_+c for a in (0, 1) for b in (0, 1) for c in (0, 1)], 1); us, n = np.unique(n, return_inverse=True); n = n.reshape(-1, 8); N = len(us); xyz = np.c_[e[0][us//(S[1]*S[2])], e[1][us//S[2] % S[1]], e[2][us % S[2]]]; tz = np.array([G.tube_z(x) for x in xyz[:, 0]]); tube = (np.hypot(xyz[:, 1], xyz[:, 2]-tz) < 15.2) & (xyz[:, 0] < C['pod']['x_tube_end'])
Kq, DB = ke(hx, h, h); Kq = Kq*2700; d = (n[:, :, None]*3+np.arange(3)).reshape(-1, 24); K = None
for k0 in range(0, len(n), 20000): q = d[k0:k0+20000]; B_ = sp.coo_matrix(((Kq[None]*em[k0:k0+20000][:, None, None]).ravel(), (np.repeat(q, 24, 1).ravel(), np.tile(q, (1, 24)).ravel())), (3*N, 3*N)).tocsr(); K = B_ if K is None else K+B_
cx, cy, cz = px[I, J_, K_], v[I, J_, K_], w[I, J_, K_]; rr = np.hypot(cx, cy); WB = np.array([5.4, 8, 11, 14, 25, 36, 40, 43, 46, 48.4]); Yc = (WB[:-1]+WB[1:])/2; nb = len(Yc); Fv = {}
for sg in (1, -1):
    for b in range(nb):
        k = (rr < 5.+1.3*h) & (cy*sg > 0) & (cz > WB[b]) & (cz < WB[b+1]) & ~isP; c = cy[k]*sg/rr[k]*em[k]; q = c/(c*abs(cy[k])/rr[k]).sum(); f = np.zeros(3*N); loc = q[:, None]*(cx[k]/rr[k])[:, None]*TM_[:, 0]+q[:, None]*(cy[k]/rr[k])[:, None]*TM_[:, 1]
        for a in range(8): [np.add.at(f, 3*n[k, a]+j, loc[:, j]/8) for j in range(3)]
        Fv[sg, b] = f
CX = xyz[n].mean(1); T3 = cKDTree(CX); NQ = max(len(q) for q in T3.query_ball_point(CX[::97], 1.0)); print('지름 2.0 mm 공 = 칸', NQ, '부피로 친 지름', round((6*NQ*hx*h*h/np.pi)**(1/3), 2), flush=True)
class Case:
    def __init__(s, bc):
        fix = np.repeat(tube, 3); y0 = xyz[:, 1] < 1e-6; [fix.__setitem__(np.nonzero(y0)[0]*3+j, True) for j in ((1,) if bc == 'S' else (0, 2))]; s.act = np.nonzero(~fix)[0]; s.K = K[s.act][:, s.act].tocsr(); q = xyz-xyz.mean(0); Bn = np.zeros((3*N, 6)); Bn[0::3, 0] = Bn[1::3, 1] = Bn[2::3, 2] = 1; Bn[0::3, 3], Bn[1::3, 3] = -q[:, 1], q[:, 0]; Bn[1::3, 4], Bn[2::3, 4] = -q[:, 2], q[:, 1]; Bn[0::3, 5], Bn[2::3, 5] = q[:, 2], -q[:, 0]
        s.ml = pyamg and pyamg.smoothed_aggregation_solver(s.K, Bn[s.act], strength=('symmetric', dict(theta=.02)), max_coarse=500, coarse_solver='splu'); s.o, s.bc, s.last = {}, bc, {}
    def unit(s, sg, b):
        if (sg, b) in s.o: return s.o[sg, b]
        t0 = time.time(); f = Fv[sg, b][s.act]; res = []; x_ = s.ml.solve(f, x0=s.last.get(sg), tol=2e-6, maxiter=1500, accel='cg', residuals=res) if s.ml else jac(s.K, f, s.last.get(sg), res); s.last[sg] = x_; u = np.zeros(3*N); u[s.act] = x_; s.o[sg, b] = (np.array([Fv[sg, a]@u for a in range(nb)]), ((u[d]@DB.T)*2700*em[:, None]).astype(np.float32)); print('   ', s.bc, sg, Yc[b], len(res), f'{np.linalg.norm(s.K@x_-f)/np.linalg.norm(f):.0e} {s.o[sg, b][0][b]:.2e}', round(time.time()-t0), flush=True); return s.o[sg, b]
    def solve(s, F, wF, sg, g, cp):      # 봉 보 + 위아래 면 틈 접촉
        yw = np.arange(6, wF+1.); nn = len(yw); K0 = beam(nn, 1., np.full(nn, EIr))+1e-6*np.diag(np.tile([1., 0], nn)); f = np.zeros(2*nn); f[-2] = F*sg; WW = np.zeros((nb, 2*nn))
        for j in range(nb): k = 2*np.nonzero((yw > WB[j]) & (yw < WB[j+1]))[0]; WW[j, k] = 1/len(k)
        B_ = WW@np.linalg.solve(K0, WW.T); wf = WW@np.linalg.solve(K0, f); use = [{nb-1}, {0}] if sg > 0 else [{0}, {nb-1}]
        for it in range(30):
            Cf = []
            for t, sf in enumerate((1, -1)): M_ = 1e-6*np.eye(nb); q = sorted(use[t]); [M_.__setitem__((a, b), (s.unit(sf, a)[0][b]+s.unit(sf, b)[0][a])/2) for a in q for b in q]; Cf.append(M_*cp)
            A_ = np.block([[B_+Cf[0], -B_], [-B_, B_+Cf[1]]]); L_ = np.linalg.cholesky((A_+A_.T)/2); p, _ = nnls(L_.T, -np.linalg.solve(L_, np.r_[g-wf, g+wf]), maxiter=20000); more = [{b for b in range(nb) if p[t*nb+b] > .3}-use[t] for t in (0, 1)]
            if not any(more): break
            use = [use[t] | more[t] for t in (0, 1)]
        assert abs(p[:nb].sum()-p[nb:].sum()-F*sg) < .5, p; return sum(p[t*nb+b]*s.unit(sf, b)[1] for t, sf in enumerate((1, -1)) for b in range(nb) if p[t*nb+b] > 1e-9), (p[:nb]-p[nb:]).round(1).tolist()
def beam(n, dy, EI):
    K = np.zeros((2*n, 2*n))
    for i in range(n-1): a = 12*EI[i]/dy**3; q = [2*i, 2*i+1, 2*i+2, 2*i+3]; K[np.ix_(q, q)] += a*np.array([[1, dy/2, -1, dy/2], [dy/2, dy*dy/3, -dy/2, dy*dy/6], [-1, -dy/2, 1, -dy/2], [dy/2, dy*dy/6, -dy/2, dy*dy/3]])
    return K
def rate(s, nm):      # 한 칸 / 지름 2.0 mm 공 평균: PLA 20, 층 11.4, 판 200, 풀 (판 옆 살의 x 방향 응력) 2.5
    M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; t = np.abs(np.linalg.eigvalsh(M)).max(1); e1 = np.minimum(em0, 1.); p = np.where(isP | isS, 0, t/e1); ly = np.where(isP | isS, 0, s[:, 1]/e1); far = CX[:, 0] < 946; p, ly = p*far, ly*far; out = dict(case=nm)
    def av(f, lim, k):
        i = int(np.argmax(f)); b = (0, i)
        for j in np.argsort(-f)[:400]: q = [a for a in T3.query_ball_point(CX[j], 1.0) if not isP[a] and not isS[a]]; b = b if len(q) < .25*NQ else max(b, (float(np.average(f[q], weights=e1[q])), int(j)))
        out[k] = round(lim/max(float(f[i]), 1e-6), 2); out[k+'_at'] = CX[i].round(1).tolist(); out[k+'2'] = round(lim/max(b[0], 1e-6), 2); out[k+'2_at'] = CX[b[1]].round(1).tolist()
    av(p, 20., 'pla'); av(ly, 11.4, 'layer')
    if isP.any():
        out['sleeve_MPa'] = round(float(np.where(isS, t, 0).max()), 1); pt = np.where(isP, t, 0); out['plate_MPa'] = round(float(pt.max()), 1); out['plate_at'] = CX[int(np.argmax(pt))].round(1).tolist(); nr = np.array([isP[a].any() for a in T3.query_ball_point(CX, hx*1.05)]) & ~isP; tau = np.where(nr, np.hypot(np.hypot(s[:, 3], s[:, 5]), np.maximum(s[:, 0], 0)), 0); out['glue_MPa'] = round(float(tau.max()), 2); b = max(float(np.average(tau[q])) for j in np.argsort(-tau)[:200] for q in [[a for a in T3.query_ball_point(CX[j], 2.8) if nr[a]]]); out['glue_avg_sf'] = round(2.5/b, 2); n9 = np.pi*5.3**2/h/h; Q9 = [(int(j), [a for a in T3.query_ball_point(CX[j], 5.3) if nr[a] and abs(CX[a][0]-CX[j][0]) < .3]) for j in np.argsort(-tau)[:1500]]; b9 = max((float(np.average(tau[q])), j) for j, q in Q9 if len(q) >= .4*n9); out['glue9_sf'] = round(2.5/b9[0], 2); out['glue9_at'] = CX[b9[1]].round(1).tolist(); out['glue_at'] = CX[int(np.argmax(tau))].round(1).tolist()
    return out
if __name__ == '__main__':
    F_ = HERE/kv.get('out', 'out/c6_gusset.json'); O = json.load(open(F_, encoding='utf8'))['rows'] if F_.exists() else []; O = [q for q in O if q['tag'] != tag]; CS = {k: Case(k) for k in 'SA'}; wn = {}
    for g, cp in ((.15, 1.), (.25, .8)):
        for sg in (1, -1):
            sig = {}
            for bc in 'SA': sig['손', bc], p1 = CS[bc].solve(50., 167., sg, g, cp); sig['비행', bc], p2 = CS[bc].solve(16.2, 197., sg, g, cp); print('  누른 힘', bc, sg, g, p1, flush=True)
            sig['착지', 'S'], _ = CS['S'].solve(3.4e3/149, 197., sg, g, cp)
            for nm, s in (('비행 대칭', sig['비행', 'S']), ('비행 반대칭 (러더)', sig['비행', 'A']), ('비행 한쪽만', (sig['비행', 'S']+sig['비행', 'A'])/2), ('착지 3.6 대칭', sig['착지', 'S']), ('손 50 N 한쪽', (sig['손', 'S']+sig['손', 'A'])/2), ('손 50 N 두 쪽', sig['손', 'S'])):
                q = dict(tag=tag, h=h, gap=g, comp=cp, dir=sg, g_plate=round(g_pl, 2), g_solid=round(g_so, 2), **rate(s, nm)); O.append(q); wn.setdefault(nm, []).append(q)
    for nm, qs in wn.items(): print('::', nm, {k: (min(q[k] for q in qs), min(qs, key=lambda q: q[k]).get(k+'_at'), min(qs, key=lambda q: q[k])['dir']) for k in ('pla', 'pla2', 'layer', 'layer2')}, '판 MPa', max(q.get('plate_MPa', 0) for q in qs), '덧관', max(q.get('sleeve_MPa', 0) for q in qs), '풀 Ø5.6', min(q.get('glue_avg_sf', 99) for q in qs), '풀 88 mm2', min((q.get('glue9_sf', 99), q.get('glue9_at')) for q in qs), flush=True)
    O = [q for q in json.load(open(F_, encoding='utf8'))['rows'] if q['tag'] != tag]+[q for q in O if q['tag'] == tag] if F_.exists() else O; F_.write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=O), ensure_ascii=False, indent=1), encoding='utf8')
