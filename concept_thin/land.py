"""착지·비행 하중 (단단한 몸 하나, 시간에 따라 풂) -> 잘린 자리마다 휨·비틀림. 손 계산급, 유한요소 아님.
다리 (3판): 발마다 RS PRO 121-214 스프링 4개를 한 관 안에 쌓음 (직렬 0.9025 N/mm). 발 고무가 접촉한 뒤 F0+K s, S1 부터 무른 받침 KS, 멈춤은 고무 KB.
마찰: O링 2개 16 N (추정, 8~24 로 봄) + 매끄러운 부싱 마찰 0.1 (추정, 0.05~0.15 로 봄). 옆힘이 겹친 길이 OV 로 비틀어 물리는 몫까지 셈: 마찰 x 옆힘 x (1 + 2 (EX-s)/(OV+s)). 중력 1 g, 날개 양력·프롭 추력 0.
휘어서 커지는 몫: 잘린 자리마다 진동수 하나짜리 스프링-질량 식 (감쇠 3 %) 에 하중을 넣어 최댓값을 뽑음 (한 방향 연결, 어림)."""
import numpy as np, geom as G
g0 = 9.81
F0, RING, MUS, K, ST, KB, EX, OV, S1, KS = 50., 16., .1, 902.5, .128, 100e3, .146, .064, .118, 20e3      # 처음 힘, O링, 부싱 마찰, 상수, 행정, 멈춤 고무 (100·400 N/mm 둘 다 봄), 다 폈을 때 드러난 길이, 겹친 길이, 무른 받침 (TPU, 추정) 이 닿는 눌림과 상수
def rot(w, dt):
    a = np.linalg.norm(w)*dt
    if a < 1e-14: return np.eye(3)
    n = w/np.linalg.norm(w); S = np.array([[0,-n[2],n[1]],[n[2],0,-n[0]],[-n[1],n[0],0]]); return np.eye(3)+np.sin(a)*S+(1-np.cos(a))*S@S
def body(pts): m = pts[:,0]; c = (m[:,None]*pts[:,1:]).sum(0)/m.sum(); r = pts[:,1:]-c; I = np.einsum('i,ij,ij->', m, r, r)*np.eye(3)-np.einsum('i,ij,ik->jk', m, r, r); return m.sum(), c, r, I
def fall(pts, feet, v=2.0, mu=0., vx=0., vy=0., pitch=0., roll=0., T=.45, dt=4e-5, stop=True):
    """x 뒤쪽 +, y 오른쪽 +, z 위 +. pitch > 0 = 앞이 들림 (뒷발 먼저). 돌려줌: 시간마다 몸 좌표의 가속도 재료와 발 힘."""
    M, c, r, I = body(pts); Ii = np.linalg.inv(I); f = feet-c; p, q = np.radians(pitch), np.radians(roll)
    R = np.array([[np.cos(p),0,np.sin(p)],[0,1,0],[-np.sin(p),0,np.cos(p)]])@np.array([[1,0,0],[0,np.cos(q),-np.sin(q)],[0,np.sin(q),np.cos(q)]])
    z = -(f@R.T)[:,2].min(); V = np.array([vx, vy, -v]); w = np.zeros(3); pos = np.array([0,0,z]); P0 = M*V.copy(); E0 = .5*M*V@V+M*g0*z; H = []; ET = []; W_d = 0.; Es = lambda x: (F0*x+.5*K*x*x+.5*KS*np.maximum(x-S1, 0)**2+.5*KB*np.maximum(x-ST, 0)**2).sum(); J = np.zeros(3); n = int(T/dt); left = 0
    for i in range(n):
        a = f@R.T; h = pos[2]+a[:,2]; u = R[:,2]; s = np.maximum(-h, 0)/u[2]; vf = V+np.cross(w, a); sd = -vf[:,2]/u[2]; on = s > 0; sp = (F0+K*s+KS*np.maximum(s-S1, 0)+KB*np.maximum(s-ST, 0))*np.clip(s/2e-4, 0, 1); kf = MUS*(1+2*np.maximum(EX-s, 0)/(OV+s)) if OV else MUS; lat = mu*sp/np.maximum(1-mu*kf, .3); fr = (RING+kf*lat)*np.tanh(sd/.03); N = np.where(on, np.maximum(sp+fr, 0), 0.)
        vh = np.hypot(vf[:,0], vf[:,1]); fh = -(mu*N/np.maximum(vh, .03))[:,None]*vf[:,:2]; F = np.c_[fh, N]; tot = F.sum(0)+[0,0,-M*g0]; tq = np.cross(a, F).sum(0); Iw = R@I@R.T; al = np.linalg.solve(Iw, tq-np.cross(w, Iw@w)); ac = tot/M
        if i % 5 == 0: H.append((i*dt, ac@R, al@R, w@R, F@R, s.copy(), R.T@np.array([0,0,-g0]), pos.copy(), R.copy()))
        if i % 5 == 0: ET.append((i*dt, .5*M*V@V+.5*w@Iw@w+M*g0*pos[2]+Es(s), *(M*V)))
        V2 = V+ac*dt; w2 = w+al*dt; vm, wm = (V+V2)/2, (w+w2)/2; W_d += ((F*(vm+np.cross(wm, a))).sum())*dt; J += tot*dt; V, w = V2, w2; pos = pos+vm*dt; R = rot(wm, dt)@R
        if i*dt > .03 and not on.any(): left += dt
        else: left = 0
        if stop and left > .06: break
    Ek = .5*M*V@V+.5*w@(R@I@R.T)@w+M*g0*pos[2]; return dict(H=H, ET=np.array(ET), energy_err=abs(E0+W_d-Ek)/E0, impulse_err=float(np.linalg.norm(J-(M*V-P0))/np.linalg.norm(P0)), absorbed=float(-W_d), E0=float(E0), M=M, c=c, r=r)
def grf_g(o): return max(h[4][:,2].sum() for h in o['H'])/o['M']/g0
def sdof(t, M, fr, ze=.03):
    if not fr: return M
    w = 2*np.pi*fr; dt = t[1]-t[0]; n = max(1, int(np.ceil(w*dt/.05))); y = np.zeros(M.shape[1]); v = y.copy(); pk = np.zeros_like(M)
    for i in range(len(t)):
        for _ in range(n): v = v+dt/n*(w*w*(M[i]-y)-2*ze*w*v); y = y+dt/n*v
        pk[i] = y
    return pk
def cuts(o, pts, feet, C):
    """C: 이름 -> dict(sel=점 고름, foot=발 고름, at=자리 m, fr=진동수). 고른 쪽이 나머지에 주는 모멘트 (Mx, My, Mz) N·m 과 힘"""
    t = np.array([h[0] for h in o['H']]); m = pts[:,0]; r = pts[:,1:]-o['c']; R = {}
    A = np.array([h[1]-h[6]+np.cross(h[2], r)+np.cross(h[3], np.cross(h[3], r)) for h in o['H']])      # 느끼는 가속도 (중력 뺌)
    FF = np.array([h[4] for h in o['H']])
    for n, c in C.items():
        s, f, p = c['sel'], c['foot'], c['at']; q = -m[s][None,:,None]*A[:,s]; Mo = np.cross(pts[s,1:]-p, q).sum(1); Fo = q.sum(1)
        if f.any(): Mo = Mo+np.cross(feet[f]-p, FF[:,f]).sum(1); Fo = Fo+FF[:,f].sum(1)
        R[n] = dict(t=t, M=Mo, F=Fo, Md=sdof(t, Mo, c.get('fr')))
    return R
