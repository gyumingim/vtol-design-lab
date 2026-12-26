"""앞 윗덮개 CF 를 얇은 판으로 푼 것 (삼각형 판 요소, 최종 검사 담당이 쓴 풀이를 가져와 살대를 더함) -> out/cover_fe.json.  GB=2.4 python ../runjob.py 13 cover_fe.py [칸 mm] [참고 이름표 x0,x1,x2 높이]
하중: 100 km/h 에서 순 Cp 1.5 로 빨림 (뚜껑 몫은 앞 나사로), 손가락 1 kg (10 N) 을 안쪽 끝 여러 곳에. 잡음: 나사 자리, 바깥 턱은 밑으로만 못 감, 오른쪽 뒤 혀는 위로만 못 감. 나사 둘레 4.8 (두꺼운 자리) 안은 응력에서 뺌. 구멍 턱의 도움은 안 셈"""
import datetime, sys, scipy.sparse as sp, scipy.sparse.linalg as sl
from body_lib import *
from matplotlib.path import Path; from scipy.spatial import cKDTree
E,nu=2700.,.35
def dkt(X,t):
    x,y=X.T; x23,x31,x12=x[1]-x[2],x[2]-x[0],x[0]-x[1]; y23,y31,y12=y[1]-y[2],y[2]-y[0],y[0]-y[1]; A2=x31*y12-x12*y31
    l=[x23**2+y23**2,x31**2+y31**2,x12**2+y12**2]; xx=[x23,x31,x12]; yy=[y23,y31,y12]
    P=[-6*a/b for a,b in zip(xx,l)]; T=[-6*a/b for a,b in zip(yy,l)]; q=[3*a*c/b for a,c,b in zip(xx,yy,l)]; r=[3*c*c/b for c,b in zip(yy,l)]; P4,P5,P6=P; t4,t5,t6=T; q4,q5,q6=q; r4,r5,r6=r
    D=E*t**3/12/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); K=np.zeros((9,9)); Bs=[]
    for a,b in((.5,0),(.5,.5),(0,.5)):
        Hxa=np.array([P6*(1-2*a)+(P5-P6)*b, q6*(1-2*a)-(q5+q6)*b, -4+6*(a+b)+r6*(1-2*a)-b*(r5+r6), -P6*(1-2*a)+b*(P4+P6), q6*(1-2*a)-b*(q6-q4), -2+6*a+r6*(1-2*a)+b*(r4-r6), -b*(P5+P4), b*(q4-q5), -b*(r5-r4)])
        Hya=np.array([t6*(1-2*a)+(t5-t6)*b, 1+r6*(1-2*a)-b*(r5+r6), -q6*(1-2*a)+b*(q5+q6), -t6*(1-2*a)+b*(t4+t6), -1+r6*(1-2*a)+b*(r4-r6), -q6*(1-2*a)-b*(q4-q6), -b*(t4+t5), b*(r4-r5), -b*(q4-q5)])
        Hxb=np.array([-P5*(1-2*b)-a*(P6-P5), q5*(1-2*b)-a*(q5+q6), -4+6*(a+b)+r5*(1-2*b)-a*(r5+r6), a*(P4+P6), a*(q4-q6), -a*(r6-r4), P5*(1-2*b)-a*(P4+P5), q5*(1-2*b)+a*(q4-q5), -2+6*b+r5*(1-2*b)+a*(r4-r5)])
        Hyb=np.array([-t5*(1-2*b)-a*(t6-t5), 1+r5*(1-2*b)-a*(r5+r6), -q5*(1-2*b)+a*(q5+q6), a*(t4+t6), a*(r4-r6), -a*(q4-q6), t5*(1-2*b)-a*(t4+t5), -1+r5*(1-2*b)+a*(r4-r5), -q5*(1-2*b)-a*(q4-q5)])
        B=np.array([y31*Hxa+y12*Hxb, -x31*Hya-x12*Hyb, -x31*Hxa-x12*Hxb+y31*Hya+y12*Hyb])/A2; K+=B.T@D@B*A2/6; Bs.append(B)
    return K,sum(Bs)/3,D
def shell(V,T,th,p,fix,F_extra,contact,iters=12):
    n=len(V); I=[];J=[];S=[]; f=np.zeros(6*n); data=[]
    for tri,tt in zip(T,th):
        q=V[tri]; ez=np.cross(q[1]-q[0],q[2]-q[0]); A=np.linalg.norm(ez)/2; ez/=2*A; ex=(q[1]-q[0])/np.linalg.norm(q[1]-q[0]); ey=np.cross(ez,ex); R=np.array([ex,ey,ez]); X=(q-q[0])@R[:2].T
        b=np.array([X[1,1]-X[2,1],X[2,1]-X[0,1],X[0,1]-X[1,1]])/2/A; c=np.array([X[2,0]-X[1,0],X[0,0]-X[2,0],X[1,0]-X[0,0]])/2/A; Bm=np.zeros((3,6)); Bm[0,::2]=b; Bm[1,1::2]=c; Bm[2,::2]=c; Bm[2,1::2]=b; Dm=E/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); Km=Bm.T@Dm@Bm*A*tt; Kb,Bb,Db=dkt(X,tt)
        K=np.zeros((18,18)); im=[0,1,6,7,12,13]; ib=[2,3,4,8,9,10,14,15,16]; K[np.ix_(im,im)]+=Km; K[np.ix_(ib,ib)]+=Kb; K[[5,11,17],[5,11,17]]+=E*tt*A*1e-4
        TT=np.kron(np.eye(6),R); K=TT.T@K@TT; ed=(6*tri[:,None]+np.arange(6)).ravel(); I.append(np.repeat(ed,18));J.append(np.tile(ed,18));S.append(K.ravel()); f[(6*tri[:,None]+np.arange(3)).ravel()]+=np.tile(ez*p*A/3,3); data.append((ed,TT,im,ib,Bm,Bb,tt))
    K=sp.csc_matrix((np.concatenate(S),(np.concatenate(I),np.concatenate(J))),(6*n,6*n)); f+=F_extra; act=np.zeros(n,bool)
    for it in range(iters):
        kd=np.zeros(6*n); kd[fix]=1e7; kd[6*np.flatnonzero(act)+2]=1e5; U=sl.spsolve(K+sp.diags(kd).tocsc(),f); w=U[2::6]; new=(contact*w>1e-6)&(contact!=0)       # contact +1: may not go up, -1: may not go down
        rel=act&(contact*w<=0); a2=new|(act&~rel)
        if (a2==act).all(): break
        act=a2
    s=[]
    for ed,TT,im,ib,Bm,Bb,tt in data:
        u=TT@U[ed]; Dm=E/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); sm=Dm@Bm@u[im]; sb=Dm@Bb@u[ib]*tt/2; m=0
        for sg in(1,-1): a,b_,c=sm+sg*sb; m=max(m,abs((a+b_)/2)+np.hypot((a-b_)/2,c))
        s.append(m)
    return U,np.array(s),act

def solve(m, cross, hc, h=3., Cp=1.5, tip=1.7, zone=None, edge=None, hr=0.):      # cross = 가로 살대 자리 [(x, 쪽)], hc = 높이. 45도로 누운 살 1.2 (가로 폭 1.7), 나사 자리에 있으면 나사 자리까지 이어짐
    import body as BO; polys = m.project().to_polygons(); inside = lambda p: sum(Path(q).contains_points(p).astype(int) for q in polys) % 2 == 1; scr = np.array([(s.x, s.y) for s in BO.bodyscrews() if s.x < BO.S2])
    xs = np.arange(-33, 158, h); ys = np.arange(-98.4, 98.5, h); X, Y = np.meshgrid(xs, ys, indexing='ij'); zz = np.arange(80, 112, .05); Z = np.zeros(X.shape)
    for i, x in enumerate(xs): f = F(np.c_[np.full(len(zz)*len(ys), x), np.repeat(ys, len(zz)), np.tile(zz, len(ys))]).reshape(len(ys), -1); Z[i] = [zz[np.where(a <= 0)[0].max()] if (a <= 0).any() else np.nan for a in f]
    ok = inside(np.c_[X.ravel(), Y.ravel()]).reshape(X.shape) & ~np.isnan(Z)
    for s in scr: ok |= np.hypot(X-s[0], Y-s[1]) < 5
    T = [];
    for i in range(len(xs)-1):
        for j in range(len(ys)-1):
            if ok[i:i+2, j:j+2].all(): T += [((i, j), (i+1, j), (i+1, j+1)), ((i, j), (i+1, j+1), (i, j+1))] if (i+j) % 2 else [((i, j), (i+1, j), (i, j+1)), ((i+1, j), (i+1, j+1), (i, j+1))]
    us = sorted({c for t in T for c in t}); mp = {c: k for k, c in enumerate(us)}; T = [[mp[c] for c in t] for t in T]; ii = np.array(us).T; V = np.c_[X[tuple(ii)], Y[tuple(ii)], Z[tuple(ii)]-.5].tolist(); n0 = len(V); th = [1.]*len(T); nt = len(T)
    def rib(line, hs, ts):      # line = 판 마디, hs = 깊이들, ts = 층마다 두께. 잰 높이는 판 밑에서
        rows = [line]
        for d in hs: rows.append([len(V)+q for q in range(len(line))]); V.extend([[V[c][0], V[c][1], V[c][2]-.5-dd] for c, dd in zip(line, d)])
        for a, b, t in zip(rows[:-1], rows[1:], ts):
            for q in range(len(line)-1): T.extend([[a[q], a[q+1], b[q+1]], [a[q], b[q+1], b[q]]]); th.extend([t, t])
    def runs(c):      # 이어진 마디 줄
        o = [[]]
        for k in c: o[-1].append(k) if not o[-1] or abs(us[k][0]-us[o[-1][-1]][0])+abs(us[k][1]-us[o[-1][-1]][1]) == 1 else o.append([k])
        return [r for r in o if len(r) > 2]
    rb = Ray_(m)
    for y in P_['rib_cf']:
        j = np.abs(ys-y).argmin(); hh = lambda x: max(0., rb(x, y)-1.)
        for r in runs([mp[(i, j)] for i in range(len(xs)) if (i, j) in mp and xs[i] > 30 and hh(xs[i]) > .4]): rib(r, [[hh(V[k][0]) for k in r]], [1.])
    if edge:
        for s in (1, -1):
            j = np.abs(ys-s*edge[0]).argmin()
            for r in runs([mp[(i, j)] for i in range(len(xs)) if (i, j) in mp and xs[i] > edge[1]]): rib(r, [[edge[2]]*len(r)], [1.2])
    for x, s, *_n in cross:
        i = np.abs(xs-x).argmin()
        for r in runs([mp[(i, j)] for j in range(len(ys)) if (i, j) in mp and s*ys[j] > 33 and s*ys[j] < 87.5]): H = hr if hr and x > 120 else hc; H = [min(H, P_['cross_cf']['h_tip']) if x > 120 and abs(V[k][1]) < P_['cross_cf']['y_tip'] else H for k in r]; rib(r, [[q/2 for q in H], H], [tip, tip])
    V = np.array(V); T = np.array(T); th = np.array(th)
    if zone: c = V[T[:nt]].mean(1); th[:nt][(c[:, 0] > zone[0]) & (c[:, 0] < zone[1]) & (abs(c[:, 1]) > zone[2]) & (abs(c[:, 1]) < zone[3])] = zone[4]
    c = V[T[:nt]].mean(1); d = c[:, None, :2]-scr[None]; d[..., 0] = np.minimum(np.abs(d[..., 0]), np.abs(d[..., 0]+3.4)+1.4*(d[..., 0] < -2)); th[:nt][(np.hypot(d[..., 0], d[..., 1]) < 4.8).any(1)] = 3.
    for x, s, *_n in cross:      # 살대와 나사 자리를 잇는 두꺼운 살 (y 78 부터, 잰 두께 4.5~5.8 (y 86~88.6), 여기서는 4.5)
        k = np.flatnonzero(np.hypot(scr[:, 0]-(_n or [x])[0], scr[:, 1]-s*94) < 1)
        for q in scr[k]: th[:nt][(c[:, 0] > q[0]-(8.2 if _n else 4.2)) & (c[:, 0] < q[0]+(-1. if _n else 4.2)) & (s*c[:, 1] > 78) & (s*c[:, 1] < 96)] = 4.5
    #     # 나사 자리의 두꺼운 살 (4.4~5 를 3 으로 봄)
    fix = np.array([6*q+a for s in scr for q in np.flatnonzero(np.hypot(V[:n0, 0]-s[0], V[:n0, 1]-s[1]) < max(3.3, h*.8)) for a in (0, 1, 2)])
    q = np.concatenate([np.c_[np.interp(np.linspace(0, 1, 40), [0, 1], [a[0], b[0]]), np.interp(np.linspace(0, 1, 40), [0, 1], [a[1], b[1]])] for p in polys for a, b in zip(p, np.roll(p, -1, 0))]); out = q[(np.abs(q[:, 1]) > 40) | (q[:, 0] < -25)]; out = out[out[:, 0] < 149]
    con = np.where(cKDTree(out).query(V[:, :2])[0] < 9.5, -1, 0); con = np.where((V[:, 0] > 150.5) & (V[:, 1] > 0), 1, con); con[n0:] = 0; cen = V[T].mean(1); far = np.hypot(cen[:, None, 0]-scr[None, :, 0], cen[:, None, 1]-scr[None, :, 1]).min(1) > 4.8; q0 = .5*1.225*(100/3.6)**2*1e-6; R = {}
    def put(nm, Fx, p):
        U, s, _ = shell(V, T, np.where(np.arange(len(T)) < nt, th, th), 0., fix, Fx, con); s = s*far; k = int(s.argmax()); R[nm] = dict(MPa=round(float(s[k]), 1), SF=round(20/float(s[k]), 2), at=cen[k].round(0).tolist(), where='살대' if k >= nt else '판', move=round(float(np.abs(U[2::6]).max()), 1)); print(nm, R[nm], flush=True)
    Fx = np.zeros(6*len(V))      # 빨림: 판에만
    for t in T[:nt]: a = V[t]; w = np.cross(a[1]-a[0], a[2]-a[0])/2*q0*Cp/3; w = w if w[2] > 0 else -w; [Fx.__setitem__(slice(6*c, 6*c+3), Fx[6*c:6*c+3]+w) for c in t]
    k = np.flatnonzero((np.abs(V[:n0, 1]) < 12) & (np.abs(V[:n0, 0]+14) < 6)); Fx[6*k+2] += q0*Cp*66*170/2/len(k); put(f'빨림 Cp {Cp}', Fx, 0)
    for x, y in [(x, s*y) for x in (45, 70, 95, 120, 145) for y in (35,) for s in (1, -1)]+[(75, 60), (115, -60)]: Fx = np.zeros(6*len(V)); k = np.flatnonzero((np.abs(V[:n0, 0]-x) < 8) & (np.abs(V[:n0, 1]-y) < 6)); Fx[6*k+2] = -10/len(k); put(f'손가락 1 kg ({x}, {y})', Fx, 0)
    return R
P_ = json.load(open(HERE/'params.json', encoding='utf8'))['body']
def Ray_(m):
    import walls as W; r = W.Ray(m); return lambda x, y: (lambda w: w[0][1]-w[0][0] if w else 0.)(r.walls((x, y, zskin(x, y)+5), (0, 0, -1)))
if __name__ == '__main__':
    h = float(sys.argv[1]) if len(sys.argv) > 1 else 3.; m = load('CF'); K = dict(cross=P_['cross_cf']['at'], h=P_['cross_cf']['h'], zone=None, edge=P_['cross_cf']['edge'], h_rear=P_['cross_cf']['h_rear']); tag = '최종'
    if len(sys.argv) > 2: tag = sys.argv[2]; K.update(json.load(open(HERE/'_cf_try.json', encoding='utf8'))[tag])      # 시험용 모양
    C = [tuple(c) for c in K['cross']]; print(tag, K); f = OUT/'cover_fe.json'; J = json.load(open(f, encoding='utf8')) if f.exists() else {}; J[f'{tag} {h:g}'] = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), cad_g=round(m.volume()*RHO, 2), shape=K, res=solve(m, C, K['h'], h, zone=K['zone'], edge=K.get('edge'), hr=K.get('h_rear', 0.))); json.dump(J, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
