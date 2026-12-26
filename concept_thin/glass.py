"""곧은 유리섬유 판다리 (6판): 크게 휘는 판 (elastica) 힘표 + 단단한 몸 + 작은 발 질량. 여러 착지를 한꺼번에 풂. 손 계산급, 유한요소 아님.
마찰은 늘 '발' 속도의 반대쪽 (멈추면 붙음). 양력·추력 0, 중력 1 g. 판 힘표와 발 질량 방식은 검사 담당의 audit_legs/leg.py 를 보고 다시 씀."""
import numpy as np
g0 = 9.81
class Leg:
    """u = 다리가 뻗는 쪽 (위에서 본 방향), z 위. mm, N. 뿌리 물림 끝에서 발까지 곧은 판"""
    def __init__(s, reach, drop, t, b, E, G=4e3, rho=1.95e-3, clamp=8., ks=150., n=26, sleeve=0., Gs=12e3):
        s.a = np.arctan2(drop, reach); s.L = L = np.hypot(drop, reach); s.ds = ds = L/n; s.S = (np.arange(n)+.5)*ds; s.th0 = np.full(n, -s.a); s.t, s.b, s.E, s.G, s.ks = t, b, E, G, ks; EI = E*b*t**3/12; Jc = b*t**3/3*(1-.63*t/b); A = (b+sleeve)*(t+sleeve); Js = 4*A*A*sleeve/2/(b+t+2*sleeve); s.GJ = G*Jc+Gs*Js; s.core = G*Jc/s.GJ; s.sl, s.As = sleeve, A; s.mass = (b*t*rho+2*(b+t+2*sleeve)*sleeve*1.8e-3)*L      # sleeve = ±45도 유리 끈통 두께 (비틀림을 나눠 받음)
        k = np.full(n, EI/ds); k[0] = EI/(ds/2+clamp); D = np.eye(n)-np.eye(n, k=-1); s.D, s.k, s.K = D, k, D.T@(k[:,None]*D)
        s.end = np.array([ds*np.cos(s.th0).sum(), ds*np.sin(s.th0).sum()]); s.build()
    def side(s, th):      # 옆 (앞뒤) 으로 1 N 밀 때 자리마다 비틀림·가로 휨 팔 (그때의 휜 모양에서), 처짐
        c, q = np.cos(th), np.sin(th); u, z = np.cumsum(c*s.ds), np.cumsum(q*s.ds); ru, rz = u[-1]-u+c*s.ds/2, z[-1]-z+q*s.ds/2; T = ru*q-rz*c; M = ru*c+rz*q; I = s.t*s.b**3/12
        return T, M, ((M**2/(s.E*I)+T**2/s.GJ).sum()*s.ds)
    def sol(s, tg, F, t):
        ds = s.ds; n = len(t)
        for _ in range(60):
            c, q = np.cos(t), np.sin(t); G = np.c_[-ds*q, ds*c]; r1 = s.K@(t-s.th0)-G@F; r2 = np.array([ds*c.sum(), ds*q.sum()])+F/s.ks-tg; H = s.K+np.diag(F[0]*ds*c+F[1]*ds*q); x = np.linalg.solve(np.block([[H, -G], [G.T, np.eye(2)/s.ks]]), -np.r_[r1, r2]); m = np.abs(x[:n]).max(); al = min(1, .3/max(m, 1e-9)); t = t+al*x[:n]; F = F+al*x[n:]
            if m < 1e-7 and np.abs(r2).max() < 1e-4: return F, t, True
        return F, t, False
    def build(s):      # 발이 (du 바깥, dz 위) 로 움직였을 때 판이 발에 주어야 하는 힘 표와 옆 상수·저장 에너지
        s.h = 2.5; us, zs = np.arange(-60, 181, s.h), np.arange(-15, 226, s.h); A = np.full((len(us), len(zs), 10), np.nan); keep = {}; i0 = int(np.argmin(np.abs(us))); j0 = int(np.argmin(np.abs(zs)))
        def put(i, j, F, t): A[i,j] = [F[0], F[1], 1/s.side(t)[2], .5*(s.k*(s.D@(t-s.th0))**2).sum()+.5*(F@F)/s.ks, *s.unit(F, t)]; keep[i,j] = (F, t)
        def row(j, i, F, t):
            F, t, ok = s.sol(s.end+[us[i], zs[j]], F, t)
            if not ok: return
            put(i, j, F, t)
            for d in (1, -1):
                f, q = F, t; k = i+d
                while 0 <= k < len(us):
                    f, q, ok = s.sol(s.end+[us[k], zs[j]], f, q)
                    if not ok or np.abs(f).max() > 4000: break
                    put(k, j, f, q); k += d
        row(j0, i0, np.zeros(2), s.th0.copy())
        for js in (range(j0+1, len(zs)), range(j0-1, -1, -1)):
            for j in js:
                p = j-1 if js.step > 0 else j+1; c = [(abs(A[i,p,0]), i) for i in range(len(us)) if np.isfinite(A[i,p,0])]
                if not c: break
                i = min(c)[1]; row(j, i, *keep[i,p])
        for j in range(len(zs)):
            ok = np.where(np.isfinite(A[:,j,0]))[0]
            if len(ok) < 3: A[:,j] = A[:,j-1]; continue
            for i in range(ok[0]-1, -1, -1): A[i,j] = 2*A[i+1,j]-A[i+2,j]
            for i in range(ok[-1]+1, len(us)): A[i,j] = 2*A[i-1,j]-A[i-2,j]
        K = np.gradient(A[:,:,2], s.h, s.h); s.us, s.zs, s.A = us, zs, np.dstack([A, *K])      # K = 옆 상수의 기울기 (에너지가 맞도록)
    def look(s, du, dz):
        x = np.clip((du-s.us[0])/s.h, 0, len(s.us)-1.001); y = np.clip((dz-s.zs[0])/s.h, 0, len(s.zs)-1.001); i, j = x.astype(int), y.astype(int); a, b = (x-i)[...,None], (y-j)[...,None]; A = s.A; return (1-a)*(1-b)*A[i,j]+a*(1-b)*A[i+1,j]+(1-a)*b*A[i,j+1]+a*b*A[i+1,j+1]
    def unit(s, F, t):      # 이 모양에서: 두께 쪽 휨 응력 (최대), 뿌리 모멘트, 옆힘 1 N 마다 가로 휨 응력·뿌리 가로 모멘트·비틀림, 두께 쪽 자름힘
        M = np.abs(s.k*(s.D@(t-s.th0))); T, Mb, _ = s.side(t); c, q = np.cos(t), np.sin(t); return M.max()/(s.b*s.t**2/6), M[0]/1e3, np.abs(Mb).max()/(s.t*s.b**2/6), abs(Mb[0])/1e3, np.abs(T).max()/1e3, np.abs(-F[0]*q+F[1]*c).max()
def ex(w):      # 회전 벡터 여러 개 -> 행렬
    a = np.linalg.norm(w, axis=1)+1e-15; n = w/a[:,None]; Z = 0*a; S = np.stack([np.stack([Z, -n[:,2], n[:,1]], 1), np.stack([n[:,2], Z, -n[:,0]], 1), np.stack([-n[:,1], n[:,0], Z], 1)], 1); return np.eye(3)+np.sin(a)[:,None,None]*S+(1-np.cos(a))[:,None,None]*(S@S)
def body(pt): m = pt[:,0]; M = m.sum(); c = (m[:,None]*pt[:,1:]).sum(0)/M; r = pt[:,1:]-c; return M, c, r, np.einsum('i,ij,ij->', m, r, r)*np.eye(3)-np.einsum('i,ij,ik->jk', m, r, r)
CHK = np.array([[-.104, 0, -.0961], [.985, 0, 0.], [-.21, .391, .02], [-.21, -.391, .02], [.625, .391, .02], [.625, -.391, .02], [.32, 1, .06], [.32, -1, .06], [.0, 0, .042], [.24, 0, .028]]); CN = ['앞 프롭', '꼬리 스키드', '모터', '모터', '모터', '모터', '날개 끝', '날개 끝', '배', '배']
def legs(q):      # q: 다리 설계. 앞·뒤 판과 발 자리, 뻗는 쪽
    o = []
    for r, f in ((q['root'][0], q['foot'][0]), (q['root'][1], q['foot'][1])):
        d = np.array(f)-r; o.append((Leg(float(np.hypot(d[0], d[1])), float(-d[2]), q['t'], q['b'], q['E'], sleeve=q.get('sleeve', 0.)), np.array(r)/1e3, np.array(f)/1e3, d[:2]/np.hypot(d[0], d[1])))
    return o
def fall(q, LG, pt, cs, T=.2, dt=5e-5, mf=None, zeta=.01, every=8, fb=None):
    """cs: 착지 조건 목록 (pitch, roll, vx, vy, v, mu 또는 발마다 mu, ks 판 상수 배). 다리 차례 = 앞오른, 앞왼, 뒤오른, 뒤왼"""
    n = len(cs); g_ = lambda k, d: np.array([float(c.get(k, d)) for c in cs]); M, c, r, I = body(pt); Ii = np.linalg.inv(I); mf = mf if mf is not None else np.array([LG[0][0].mass]*2+[LG[1][0].mass]*2)*.25e-3+q['shoe_g']/1e3; mf = mf[None,:]
    f = np.array([(L[2][0], s*L[2][1], L[2][2]) for L in LG for s in (1, -1)])-c; eu = np.array([(L[3][0], s*L[3][1], 0) for L in LG for s in (1, -1)]); et = np.c_[-eu[:,1], eu[:,0], 0*eu[:,0]]; ks = g_('ks', 1)[:,None]
    p, a = np.radians(g_('pitch', 0)), np.radians(g_('roll', 0)); O, E1 = 0*p, 0*p+1; m3 = lambda *R: np.stack([np.stack(x, 1) for x in R], 1); R = m3((np.cos(p), O, np.sin(p)), (O, E1, O), (-np.sin(p), O, np.cos(p)))@m3((E1, O, O), (O, np.cos(a), -np.sin(a)), (O, np.sin(a), np.cos(a)))
    pf = f@np.transpose(R, (0, 2, 1)); X = np.zeros((n, 3)); X[:,2] = -pf[:,:,2].min(1); pf = pf+X[:,None]; V = np.stack([g_('vx', 0), g_('vy', 0), -g_('v', 2.)], 1); w = np.zeros((n, 3)); vf = np.repeat(V[:,None], 4, 1); mu = np.array([np.broadcast_to(c_.get('mu', 0.), 4) for c_ in cs]).astype(float); snag = mu > 2; brk = np.zeros((n, 4), bool)
    H = {k: [] for k in ('A', 'al', 'w', 'F', 'd', 'N', 'fr', 'vh', 'X', 'nose', 'tilt', 'zf', 'E')}; clr = np.full((n, len(CHK)), 9.); hit = np.full(n, np.inf); hw = np.full(n, -1); Kg = 6e4; cg = 2*.5*np.sqrt(Kg*mf); cl = 2*zeta*np.sqrt(1500*mf)*3; E0 = .5*(M+mf.sum())*(V**2).sum(1); W_ = lambda v: np.einsum('nij,nj->ni', R, v)
    for i in range(int(T/dt)):
        d = np.einsum('nki,nij->nkj', pf-X[:,None], R)-f; du = (d*eu).sum(2)*1e3; dl = (d*et).sum(2); dz = d[:,:,2]*1e3; q0, q1 = LG[0][0].look(du[:,:2], dz[:,:2]), LG[1][0].look(du[:,2:], dz[:,2:]); q_ = np.concatenate([q0, q1], 1)
        vr = np.einsum('nki,nij->nkj', vf-V[:,None], R)-np.cross(w[:,None], f+d); q2 = .5*(dl*1e3)**2; Fl = ((q_[:,:,0]+q2*q_[:,:,10])[:,:,None]*eu+(q_[:,:,2]*1e3*dl)[:,:,None]*et)+(q_[:,:,1]+q2*q_[:,:,11])[:,:,None]*np.array([0, 0, 1.]); Fl = Fl*ks[:,:,None]+(cl[:,:,None]*vr)
        Fw = np.einsum('nki,nji->nkj', Fl, R); pen = np.maximum(-pf[:,:,2], 0); N = np.where(pen > 0, np.maximum(Kg*pen-cg*vf[:,:,2], 0), 0)
        if snag.any() and fb: b_ = snag & (np.hypot(Fw[:,:,0], Fw[:,:,1]) > fb) & (N > 0); mu = np.where(b_, .4, mu); brk |= b_; snag &= ~b_
        a_ = -Fw/mf[:,:,None]; a_[:,:,2] += N/mf-g0; vs = vf+a_*dt; sp = np.hypot(vs[:,:,0], vs[:,:,1]); cut = np.minimum(sp, mu*N*dt/mf); fac = 1-cut/np.maximum(sp, 1e-12)
        A = Fw.sum(1)/M; tq = np.cross(f+d, Fl).sum(1); al = (tq-np.cross(w, w@I))@Ii
        if i % every == 0:
            z = X[:,2:3]+((CHK-c)@R.transpose(0, 2, 1))[:,:,2]; live = np.isinf(hit); clr = np.where(live[:,None], np.minimum(clr, z), clr); b_ = live & (z.min(1) < 0); hit[b_] = i*dt; hw[b_] = z.argmin(1)[b_]; Kr = .5*np.einsum('ni,ij,nj->n', w, I, w)
            for k, v in dict(A=np.einsum('ni,nij->nj', A, R), al=al, w=w, F=Fl, d=d, N=N, fr=cut*mf/dt, vh=sp*fac, X=X, nose=np.degrees(np.arcsin(np.clip(R[:,2,0], -1, 1))), tilt=np.degrees(np.arccos(np.clip(R[:,2,2], -1, 1))), zf=pf[:,:,2], E=.5*M*(V**2).sum(1)+Kr+M*g0*(X[:,2]-X[0,2]*0)+(.5*mf*(vf**2).sum(2)+mf*g0*pf[:,:,2]+q_[:,:,3]/1e3*ks+.5*q_[:,:,2]*1e3*dl**2*ks+.5*Kg*pen**2).sum(1)).items(): H[k].append(v.copy())
        vf = vs.copy(); vf[:,:,:2] *= fac[:,:,None]; pf = pf+vf*dt; V = V+(A-[0, 0, g0])*dt; X = X+V*dt; w = w+al*dt; R = R@ex(w*dt)
    H = {k: np.array(v) for k, v in H.items()}; return dict(H, M=M, c=c, r=r, m=pt[:,0], I=I, f=f, clr=clr*1e3, hit=hit, hw=hw, dt=dt*every, brk=brk, cs=cs, eu=eu, et=et, mf=mf, stroke=(H['d'][:,:,:,2].max((0, 2))*1e3))
def cut(o, sel, foot, at):      # 고른 무게와 다리가 나머지에 주는 모멘트 [시간, 경우, 3]. at = 스케치 좌표 m
    at = np.array(at)-o['c']; m = o['m'][sel]; r = o['r'][sel]; S = (m[:,None]*r).sum(0); m0 = m.sum(); Q = np.einsum('k,ki,kj->ij', m, r-at, r); A, al, w = o['A'], o['al'], o['w']; tr = np.trace(Q); w2 = (w**2).sum(2)[:,:,None]
    Mo = np.cross(S-m0*at, A)+(al*tr-al@Q)+np.cross(w@Q.T, w)+w2*np.cross(at, S); Mo = -Mo; Fo = -(m0*A+np.cross(al, S)+np.cross(w, np.cross(w, S)))
    for k in foot: ar = o['f'][k]+o['d'][:,:,k]-at; Mo = Mo+np.cross(ar, o['F'][:,:,k]); Fo = Fo+o['F'][:,:,k]
    return Mo, Fo
def sdof(M, f, dt, ze=.03):
    w = 2*np.pi*f; n = max(1, int(np.ceil(w*dt/.05))); y = np.zeros(M.shape[1:]); v = y.copy(); o = np.empty_like(M)
    for i in range(len(M)):
        for _ in range(n): v = v+dt/n*(w*w*(M[i]-y)-2*ze*w*v); y = y+dt/n*v
        o[i] = y
    return o
def strip(o, LG):      # 판 응력: 순간마다 힘표의 모양에서 읽음 (최댓값끼리 더해 조금 나쁘게 봄). 경우마다 가장 나쁜 값
    R = []; n = o['F'].shape[1]; ks = np.array([c.get('ks', 1.) for c in o['cs']])[None,:]
    for k in range(4):
        L = LG[k//2][0]; b, h = L.b, L.t; d = o['d'][:,:,k]*1e3; A = L.look(d@o['eu'][k], d[:,:,2]); Ft = np.abs(o['F'][:,:,k]@o['et'][k]); sb, se = A[...,4]*ks, Ft*A[...,6]; tq = Ft*A[...,8]; tt = L.core*tq*1e3*(1+.6*h/b)*3/(b*h*h); tv = 1.5*np.hypot(A[...,9]*ks, Ft)/(b*h)
        R.append(np.stack([sb+se, tt+tv, np.hypot(.75*tt, tv), A[...,5]*ks, Ft*A[...,7], tq, (1-L.core)*tq*1e3/(2*L.As*max(L.sl, 1e-9)) if L.sl else 0*tq, np.hypot(o['F'][:,:,k,0], o['F'][:,:,k,1])], 2).max(0))
    R = np.max(R, 0); return [dict(zip(('sig', 'tau', 'glue', 'M0', 'Me', 'tq', 'sl', 'Fh'), map(float, r))) for r in R]
