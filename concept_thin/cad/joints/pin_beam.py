"""뿌리 핀을 탄성 받침 위의 보로 풀어 (틈 있음, 밀기만 함) 받침마다 힘이 어떻게 나뉘는지 봄 -> out/pin_beam.json. python pin_beam.py
핀: B8R (y 34.5~54, 틈 지름 0.4), 리브 y 115 (카본 2 mm, 틈 지름 0.4), 먼 받침 (C2). 날개는 가만히 있고 몸통이 B8R 을 민다. 합력 F 가 되도록 B8R 을 밀어 올림.
먼 받침의 무름은 입체 풀이의 단위 해 (out/pin_unit_u.npz, 띠 4 mm) 에서: 전체 무름 C 를 그대로 씀. B8R 과 견줌 계산에는 Winkler k (N/mm 당 mm) 를 씀."""
import os; os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'); import json, pathlib, datetime, numpy as np
H = pathlib.Path(__file__).resolve().parent; T = 33.0; F = T*1e3/79; E = 53700.; CAL = 1.56
I = lambda D, d=0.: np.pi/64*(D**4-d**4)
def solve(Fb, EI, far, gapf, kB=1500., gB=.2, gR=.2, C=None, yb=(34., 55.), dy=1., scaleC=1., nogap=False, coneB=0.):
    """far = (띠 가운데 y 들), gapf = 띠마다 반지름 틈 (mm). 돌려줌: B8R 압력, 리브 힘, 먼 받침 띠 힘"""
    y = np.arange(26, 238+dy/2, dy); n = len(y); K = np.zeros((2*n, 2*n))      # 보 요소 (w, th)
    for i in range(n-1):
        a = 12*EI(y[i]+dy/2)/dy**3; k = a*np.array([[1, dy/2, -1, dy/2], [dy/2, dy*dy/3, -dy/2, dy*dy/6], [-1, -dy/2, 1, -dy/2], [dy/2, dy*dy/6, -dy/2, dy*dy/3]]); q = [2*i, 2*i+1, 2*i+2, 2*i+3]; K[np.ix_(q, q)] += k
    ib = np.where((y >= yb[0]) & (y <= yb[1]))[0]; ir = int(np.argmin(abs(y-115))); kr = 2e4; W = np.zeros((len(far), 2*n))      # 띠 평균 w
    for j, c in enumerate(far): q = np.where(abs(y-c) <= (far[1]-far[0])/2+.01)[0]; W[j, 2*q] = 1/len(q)
    kb = kB*dy*(yb[1]-yb[0])/(len(ib)*dy); Cf = C*scaleC; ff = np.zeros(2*n)
    # 몸통 쪽: 핀이 아래로 눌림 (-F). 리브는 위 (+) 로 받침, 먼 받침은 핀이 위로 밀어 (-) 로 받음. 접촉 목록을 되풀이해 찾음
    gc = -coneB*(y[ib]-33.6)/21.9; lo, hi = -40., 0.
    def eq(zb):
        cb = np.ones(len(ib), bool); cf = np.ones(len(far), bool)
        for _ in range(25):
            A = K.copy(); b = ff.copy()
            for m, i in enumerate(ib):      # B8R 의 면: w = zb + gB (위쪽 면이 핀을 아래로 누름)
                if cb[m]: A[2*i, 2*i] += kb; b[2*i] += kb*(zb-gc[m])
            A[2*ir, 2*ir] += kr; b[2*ir] += kr*(-gR if not nogap else 0.)
            j = np.where(cf)[0]
            if len(j): S = np.linalg.inv(Cf[np.ix_(j, j)]); A += W[j].T@S@W[j]; b += W[j].T@S@gapf[j]
            u = np.linalg.solve(A+1e-9*np.eye(2*n), b); pb = kb*(u[2*ib]-zb+gc); rf = np.zeros(len(far))
            if len(j): rf[j] = S@(W[j]@u-gapf[j])
            nb = np.where(cb, pb > -1e-6, u[2*ib] > zb-gc+1e-9); pen = W@u-gapf-Cf@rf; nf = np.where(cf, rf > -1e-6, pen > 1e-9)
            if (nb == cb).all() and (nf == cf).all(): break
            cb, cf = nb, nf
        return u, np.maximum(pb, 0)*cb, rf, -kr*(u[2*ir]+(gR if not nogap else 0.))
    for _ in range(22):
        zb = (lo+hi)/2; u, pb, rf, rr = eq(zb)
        if pb.sum() < Fb: hi = zb
        else: lo = zb
    solve.zb, solve.dB = zb, u[2*ib]-zb+gc; solve.wf = W@u; return u, y, pb/dy*1., rf, rr, y[ib]      # dB: 누르는 면에서 떨어진 양 (- 면 떨어짐)
def stress(rf, Z):      # 띠 힘 -> 입체 해를 겹쳐 가장 큰 주응력 (받침 구멍 둘레, cal 곱함)
    SG, P, Yc = Z['SG'], Z['P'], Z['Yc']; s = np.tensordot(rf, SG, 1); M = np.zeros((len(s), 3, 3)); M[:, 0, 0], M[:, 1, 1], M[:, 2, 2] = s[:, :3].T; M[:, 0, 1] = M[:, 1, 0] = s[:, 3]; M[:, 1, 2] = M[:, 2, 1] = s[:, 4]; M[:, 0, 2] = M[:, 2, 0] = s[:, 5]; v = np.abs(np.linalg.eigvalsh(M)).max(1); rr, yy = P[:, 3], P[:, 1]; k = (rr > 7.75) & (rr < 12) & (yy > Yc[0]-(Yc[1]-Yc[0])/2); return float((v*k).max())*CAL
def report(nm, u, y, pb, rf, rr, yb, Z, W0): a = stress(rf, Z); yc = float((pb*yb).sum()/pb.sum()); d = dict(name=nm, far=[round(float(q)) for q in rf], far_N=round(float(rf.sum())), rib_N=round(float(rr)), far_MPa=round(a, 1), far_SF=round(20/a, 2), B8R_center=round(yc, 1), B8R_peak_over_mean=round(float(pb.max()/(pb.sum()/len(pb))), 2), B8R_contact_mm=int((pb > .02*pb.max()).sum())); print(d, flush=True); return d
if __name__ == '__main__':
    Z = {k: v for k, v in np.load(H/'out/pin_unit_u.npz').items()}; Yc, C = Z['Yc'], Z['C']; o = []; tube = lambda y: E*(I(14) if 70 < y < 150 else I(14, 10)); solid = lambda y: E*I(14); G0 = np.full(len(Yc), .15)
    o.append(report('지금: 곧은 구멍 14.3, 관+봉', *solve(F, tube, Yc, G0, C=C), Z, 0)); print(' 리브와 핀 사이가 풀로 찬 경우'); o.append(report('같음, 리브 틈 0', *solve(F, tube, Yc, G0*0, C=C, nogap=True), Z, 0)); o.append(report('(a) 속 찬 카본 Ø14', *solve(F, solid, Yc, G0*0, C=C, nogap=True), Z, 0))
    # (b) 벌어진 구멍: 최대 하중에서 고르게 눌리게 하는 틈을 셈
    for i0, nm in ((0, 'y 181~229'), (2, 'y 189~229')):
        n = len(Yc); r = np.zeros(n); r[i0:] = 1; M0 = F*(115-48.); r *= M0/(r@(Yc-115)); yy = np.linspace(115, 238, 1231); d = yy[1]-yy[0]; M = np.array([(r*np.maximum(Yc-q, 0)).sum() for q in yy]); th = np.cumsum(M/np.array([tube(q) for q in yy]))*d; wb = np.interp(Yc, yy, np.cumsum(th)*d); base = wb+C@r; A = np.c_[Yc-115]; ph = max((base/(Yc-115))[i0:]); g = ph*(Yc-115)-base; g -= g[i0:].min(); print(nm, '고르게 되는 틈 (반지름, mm)', g.round(3), '기울기', round(ph, 4))
        t0, t1 = g[i0], g[-1]
        for A0 in (.0, .1, .2, .3, .4):      # 안쪽 끝에서 A0 만큼 벌어진 원뿔 (바깥 끝은 틈 0.05)
            gc = .05+A0*np.clip((Yc[-1]-Yc)/(Yc[-1]-Yc[i0]), 0, 2); gc[:i0] += 1.; res = []
            for f in (.25, .5, .75, 1.):
                for sc in (.8, 1., 1.25): u, y, pb, rf, rr, yb = solve(F*f, tube, Yc, gc, C=C, scaleC=sc, nogap=True); res.append((f, sc, round(20/stress(rf, Z), 2)))
            print('  원뿔', A0, [q for q in res if q[1] == 1.], '무름 0.8 / 1.25, 온 하중', [q[2] for q in res if q[0] == 1.]); o.append(dict(name=f'(b) 원뿔 {nm} 안쪽 +{A0}', sf=res))
    # Winkler 로 다시 (독립 견줌): 먼 받침과 B8R
    for k in (500., 1000., 2000.):
        Cw = np.eye(len(Yc))/(k*4); u, y, pb, rf, rr, yb = solve(F, tube, Yc, G0*0, C=Cw, nogap=True); be = (k/(4*E*I(14, 10)))**.25; print('Winkler k', k, '먼 받침 띠', rf.round(), '첫 띠 몫', round(rf.max()/rf.sum(), 2), 'beta', round(be, 3), '특성 길이 1/beta', round(1/be, 1))
    for kB in (500., 1000., 2000.):
        for g in (.05, .2):
            u, y, pb, rf, rr, yb = solve(F, tube, Yc, G0*0, C=C, kB=kB, gB=g, nogap=True); print('B8R k', kB, '최대/평균', round(float(pb.max()/(pb.sum()/len(pb))), 2), '닿은 길이', int((pb > .02*pb.max()).sum()), '가운데 y', round(float((pb*yb).sum()/pb.sum()), 1), '핀 기울기', round(float(u[2*int((44-26)/2)+1]), 4)); o.append(dict(name=f'B8R k {kB:g}', peak_over_mean=float(pb.max()/(pb.sum()/len(pb)))))
    # 안쪽 스파 (Ø20/16): 허브 고리 y 382~409, 붐 15.1 N·m 를 79 mm 간격으로
    EIs = E*I(20, 16); L_ = 26.; Rm = 15.1e3/79+60; ths = 15.1e3*79/(6*EIs)
    for k in (500., 1500.): p = Rm/L_; print('스파 고리 k', k, '평균 N/mm', round(p, 1), '기울기', round(ths, 5), '끝 더해짐 N/mm', round(k*ths*L_/2, 1), '최대/평균', round(1+k*ths*L_/2/p, 2))
    (H/'out/pin_beam.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), rows=o), ensure_ascii=False, indent=1, default=float), encoding='utf8')
