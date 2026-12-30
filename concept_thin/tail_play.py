"""C45 의 풀이 다 떨어져 꼬리관 뿌리에 틈 (유격) 이 생겼을 때의 꼬리 떨림. 틈을 스프링 안에 그대로 넣음. 계산만, 잰 것 없음.
python cad/runjob.py 15 tail_play.py [표본=60] [시간으로 푸는 표본=12]   [요 스프링]  -> tail_play_<요>.json
식: flutter.py 의 tail() 그대로. 뿌리 스프링 앞에 ±d 의 빈틈을 이어 붙임 (직렬이므로 정확함). (1) 기술함수: 흔들림 크기마다 같은 값의 스프링으로 바꿔 어느 속도에서 멈추지 않는 떨림이 생기나. (2) 시간 적분: 툭 친 뒤 6 초, 마지막 1 초의 크기와 뿌리 모멘트.
대칭 = 피치 틈, 반대칭 = 롤 틈. 요 틈은 joints 어림. 양력·무게가 한쪽으로 누르는 힘은 안 넣음 (넣으면 틈이 닫혀 덜 떰). 틈 속 마찰도 안 넣음."""
import sys, json, datetime, numpy as np, flutter as T
from scipy.linalg import eigh, eigvals, expm
F = T.F; D = np.radians; NM = 12; R = dict(T.TR, 러더스프링=(1.5, 4.)); KP, KR, KY = 4400., 2280., float(sys.argv[3]) if len(sys.argv) > 3 else 2000.      # joints 12-30 오후 (고친 풀이), 풀도 PLA 도 없이 핀·관·판만: 피치, 롤, 요 N·m/rad. 요는 위 값 11600 (판이 옆으로 안 움직임), 아래 값 2000 (판이 0.4 mm 움직인다는 손 어림)
CASES = [('대칭', '피치 틈 0.155도', [('b', D(.155))]), ('반대칭', '롤 틈 0.185도', [('t', D(.185))]), ('반대칭', '롤 0.185 + 요 0.18도', [('t', D(.185)), ('b', D(.18))])]
cap = {}
def grab(M, K, P, V, z, extra=None, **k): cap.update(M=M, K=K, P=P); return np.inf, np.inf, np.zeros(9)
def model(p, bc, inp):
    p = dict(p, 몸통굽힘스프링=KP if bc == '대칭' else KY, 몸통비틀림스프링=KR); old, dv = T.solve, T.diverge; T.solve, T.diverge = grab, lambda *a: 0
    try: T.tail(p, bc)
    finally: T.solve, T.diverge = old, dv
    B = F.Beam(np.linspace(.048, .36, 10), 5); n = B.S.n; iz, ith, iph = (B.ex+k for k in (1, 2, 3)); drop = {n-1, 3*B.N}|({iph} if bc == '대칭' else set()); keep = [i for i in range(n) if i not in drop]; at = {d: i for i, d in enumerate(keep)}
    L1, L2 = .130, .435; E1, E2 = (p['E관']*1e9*T.Ip(28, d)*1e-12 for d in (24, 26)); Fx = np.zeros((2, 2)); r = np.array([L1+L2, 1.])
    for a, b, EI in ((0, L1, E1), (L1, L1+L2, E2)): q = np.linspace(a, b, 60); s = np.c_[L1+L2-q, np.ones(60)]; Fx += np.trapezoid(s[:, :, None]*s[:, None, :], q, axis=0)/EI
    K0 = np.linalg.inv(Fx+np.outer(r, r)/p['몸통굽힘스프링'])/2; Q = np.diag([1., -1. if bc == '대칭' else 1.]); GJ = p['G관']*1e9*2e-12; kt = .5/(L1/GJ/T.Ip(28, 24)+L2/GJ/T.Ip(28, 26)+1/KR); N = len(keep); Bf, C, km = [], [], []
    for k, _ in inp:
        b, c = np.zeros((2, N))
        if k == 'b': k_ = r@K0@r; b[[at[iz], at[ith]]] = Q@K0@r; c[[at[iz], at[ith]]] = Q@K0@r/k_; km.append(2*k_)
        else: b[at[iph]] = kt; c[at[iph]] = 1; km.append(2*kt)
        Bf.append(b); C.append(c)
    M, K, P = cap['M'], cap['K'], cap['P']; w2, Q = eigh(K, M, subset_by_index=[0, NM-1]); H, dy, co, bs = P; Hq = H@Q; S = len(dy); Ma, Da, Ka = np.zeros((3, NM, NM)); Rq, Gq, Dq = np.zeros((3, S, NM))
    for s in range(S): m, d, k, r_, g, dd = co[s]; h = Hq[s]; Ma += dy[s]*h.T@m@h; Da += dy[s]*h.T@d@h; Ka += dy[s]*h.T@k@h; Rq[s] = dy[s]*r_@h; Gq[s] = g@h; Dq[s] = dd@h
    return dict(w2=w2, Mi=np.linalg.inv(np.eye(NM)+Ma), Ka=Ka, Da=Da, R=Rq, G=Gq, D=Dq, bs=bs, S=S, z=p['감쇠'], B=Q.T@np.array(Bf).T, C=np.array(C)@Q, km=np.array(km))
def ss(m, v):      # x' = L x + B psi,  psi = sat(C x, d)
    n, S = NM, m['S']; w = np.sqrt(m['w2']); A1, A2, b1, b2 = .165, .335, .0455, .3; N = 2*n+2*S; L = np.zeros((N, N)); Mi, RT = m['Mi'], m['R'].T
    L[:n, n:2*n] = np.eye(n); L[n:2*n, :n] = Mi@(-np.diag(m['w2'])-v*v*m['Ka']+.5*v*v*RT@m['G']); L[n:2*n, n:2*n] = Mi@(-np.diag(2*m['z']*w)-v*m['Da']+.5*v*RT@m['D']); L[n:2*n, 2*n:2*n+S] = Mi@RT*A1*v; L[n:2*n, 2*n+S:] = Mi@RT*A2*v
    for j, bb in ((0, b1), (1, b2)): i = slice(2*n+j*S, 2*n+(j+1)*S); f = bb*v/m['bs']; L[i, :n] = f[:, None]*v*m['G']; L[i, n:2*n] = f[:, None]*m['D']; L[i, i] = -np.diag(f)
    B = np.zeros((N, m['B'].shape[1])); B[n:2*n] = Mi@m['B']; C = np.zeros((m['C'].shape[0], N)); C[:, :n] = m['C']; return L, B, C
DF = lambda a: 2/np.pi*(np.arcsin(1/a)+np.sqrt(1-1/a**2)/a)      # sat 의 기술함수, a = 크기/틈 >= 1
AM = np.array([1.0001, 1.02, 1.05, 1.1, 1.2, 1.35, 1.6, 2, 3, 5, 10, 30]); VV = np.arange(20, 121, 10)
def grow(L, B, C, a): e = eigvals(L+DF(a)*B@C); e = e[np.abs(e.imag) > 9]; i = e.real.argmax(); return e.real[i], abs(e.imag[i])/2/np.pi
def run(m, v, d, t=6., dt=1e-4):
    L, B, C = ss(m, v); N = len(L); k = len(d); G = expm(np.block([[L, B], [np.zeros((k, N+k))]])*dt); Ad, Bd = G[:N, :N], G[:N, N:]; X = np.zeros((N, 4)); w, Q = np.linalg.eig(L+B@C); j = np.argsort(-np.where(w.imag > 9, w.real, -1e9))[0]
    for i, s in enumerate((1.05, 2, 5, 20)): q = Q[:, j].real; X[:, i] = q*s*d[0]/max(abs(C@Q[:, j])[0], 1e-12)      # 가장 불안한 모드 모양으로, 틈의 1.05~20 배로 툭 침
    n = int(t/dt); d = np.asarray(d)[:, None]; hi = np.zeros((k, 4)); lo = np.zeros((k, 4)); mo = np.zeros((k, 4)); z0 = None
    for i in range(n):
        y = C@X; u = np.clip(y, -d, d); X = Ad@X+Bd@u
        if i > n*5//6: hi = np.maximum(hi, y); lo = np.minimum(lo, y); mo = np.maximum(mo, abs(y-u)*m['km'][:, None])
        if i % 2000 == 0 and np.abs(X).max() > 1e4: return None
    return (hi-lo)/2, mo
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60; ns = int(sys.argv[2]) if len(sys.argv) > 2 else 12; O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), n=n, n_time=ns, K=dict(피치=KP, 롤=KR, 요=KY), V=VV.tolist())
    for bc, nm, inp in CASES:
        P = F.lhs(R, n); MD = [model(p, bc, inp) for p in P]; d = [q[1] for q in inp]; g = np.array([[[grow(*ss(m, v/3.6), a)[0] for a in AM] for v in VV] for m in MD])
        bad = g > 0; big = [[float(AM[np.nonzero(bad[:, i].any(0))[0]].max()) if bad[:, i].any() else 0.] for i in range(len(VV))]; o = dict(기술함수=dict(떠는_표본_몫=[round(float(bad[:, i].any(1).mean()), 2) for i in range(len(VV))], 가장_큰_크기_틈의_배=[b[0] for b in big])); print(bc, nm, 'km/h', VV.tolist(), '\n  기술함수', o, flush=True)
        od = np.argsort(-g.max((1, 2)))[:ns]; TT = {}
        for i, v in enumerate(VV):
            r = [run(MD[k], v/3.6, d) for k in od]; f = [q for q in r if q is not None]; TT[int(v)] = dict(커짐=len(r)-len(f), 크기_도=[round(float(np.degrees(max(q[0][j].max() for q in f))), 3) for j in range(len(d))], 뿌리_Nm=[round(float(max(q[1][j].max() for q in f)), 2) for j in range(len(d))]) if f else dict(커짐=len(r)); print('  ', v, 'km/h', TT[int(v)], flush=True)
        o['시간'] = TT; O[f'{bc}: {nm}'] = o; json.dump(O, open(T.H_/f'tail_play_{KY:.0f}.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
