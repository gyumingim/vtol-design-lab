"""얇은 몸통 겉모양 (3D 보기 좌표, mm, x 뒤쪽 +). index.html 과 같은 식. y 155 안쪽 = 밑그림 단면 그대로, 310 바깥 = SD7062, 사이는 섞음."""
import json, pathlib, numpy as np
HERE = pathlib.Path(__file__).parent; ROOT = HERE.parent; ZW = 66.
ST = np.array([[0,-90,480,.1375],[45,-42,425,.138],[95,22,350,.138],[155,86,274,.14],[225,130,224,.14],[310,146,206,.14],[1000,250,150,.14]], float)   # y, 앞끝 x, 시위, 두께비. 가운데 두께 62 → 66 mm (배터리 때문), 끝 0.12 → 0.14 (SD7062), 끝 앞전 178 → 250 (뒤로 젖힘)
U = (1-np.cos(np.linspace(0, np.pi, 49)))/2
_f = np.array(json.load(open(ROOT/'results_2m/page_2m.json', encoding='utf8'))[0]['foil']); _i = int(np.argmin(_f[:,0]))
SDU, SDL = np.interp(U, _f[:_i+1][::-1,0], _f[:_i+1][::-1,1]), np.interp(U, _f[_i:,0], _f[_i:,1])
SDU[-1] = SDL[-1] = 0.; SDU[0] = SDL[0] = 0.
def at(y, ST=ST):
    y = abs(y); n = len(ST); i = 0
    while i < n-2 and y > ST[i+1][0]: i += 1
    a, b = ST[i], ST[i+1]; h = b[0]-a[0]; t = (y-a[0])/h; out = []
    for k in (1,2,3):
        s = lambda j: (ST[min(n-1,j+1)][k]-ST[max(0,j-1)][k])/(ST[min(n-1,j+1)][0]-ST[max(0,j-1)][0]); lin = (b[k]-a[k])/h
        m0 = lin if i == n-2 else (lin*.7 if i == 0 else s(i)); m1 = (lin if i == n-2 else (ST[-1][k]-b[k])/(ST[-1][0]-b[0])) if i >= n-3 else s(i+1)
        out.append((2*t**3-3*t*t+1)*a[k]+(t**3-2*t*t+t)*h*m0+(-2*t**3+3*t*t)*b[k]+(t**3-t*t)*h*m1)
    return out
def foil(y, tc):      # 위·아래 (시위로 나눈 값)
    th = 5*tc*(.2969*np.sqrt(U)-.126*U-.3516*U**2+.2843*U**3-.1036*U**4); cb = .025*4*U*(1-U); w = np.clip((abs(y)-155)/155, 0, 1); w = w*w*(3-2*w); k = tc/.14
    m, h = (SDU+SDL)/2, (SDU-SDL)/2*k
    return (1-w)*(cb+th)+w*(m+h), (1-w)*(cb-th)+w*(m-h)
def zlim(x, y, ST=ST):      # 겉면 아래·위 z (없으면 nan)
    le, c, tc = at(y, ST); u = (x-le)/c
    if u < 0 or u > 1: return np.nan, np.nan
    a, b = foil(y, tc); return ZW+c*np.interp(u, U, b), ZW+c*np.interp(u, U, a)
def seg(y0, y1, n=200, ST=ST):      # 한쪽: 겉넓이 mm2, 속 부피 mm3, 넓이 중심 x, 부피 중심 x
    ys = np.linspace(y0, y1, n); P = []; A = []; XA = []; XP = []
    for y in ys:
        le, c, tc = at(y, ST); a, b = foil(y, tc); p = np.array([[u*c+le, q*c] for u, q in zip(U, a)]); q = np.array([[u*c+le, v*c] for u, v in zip(U, b)]); s = 0; sx = 0
        for r in (p, q): d = np.hypot(*np.diff(r, axis=0).T); s += d.sum(); sx += (d*(r[1:,0]+r[:-1,0])/2).sum()
        t = (a-b)*c; ar = np.trapezoid(t, U*c); P.append(s); XP.append(sx); A.append(ar); XA.append(np.trapezoid(t*(U*c+le), U*c))
    I = lambda v: np.trapezoid(v, ys); return dict(wet=I(P), vol=I(A), xwet=I(XP)/I(P), xvol=I(XA)/I(A))
def ref(ST=ST):
    ys = np.linspace(0, 1000, 801); L = np.array([at(y, ST)[:2] for y in ys]); S = 2*np.trapezoid(L[:,1], ys); mac = 2/S*np.trapezoid(L[:,1]**2, ys); xm = 2/S*np.trapezoid(L[:,1]*L[:,0], ys); return S, mac, xm

# ==== 비틀림과 매끈한 겉모양 (8판). 바깥 날개 y >= 411 과 V 판 모양은 82beee1 에서 고정 ====
SPAR_AX = ((230., 301., 74.), (282., 904., 72.3))      # 바깥 스파 가운데 선: 비틀림 축
def twist(y): return 2.*max(0., (abs(y)-408.75)/591.25)      # 앞전이 내려가는 각 (도)
def sec3(y, n=None):
    """y 자리 날개꼴 3D 점 (위 앞전→뒷전, 아래 앞전→뒷전), 비틀림 포함"""
    le, c, tc = at(y); a, b = foil(y, tc); t = np.radians(twist(y)); s = (abs(y)-SPAR_AX[0][1])/(SPAR_AX[1][1]-SPAR_AX[0][1]); ax, az = (SPAR_AX[0][i]+s*(SPAR_AX[1][i]-SPAR_AX[0][i]) for i in (0, 2)); o = []
    for q in (a, b): X, Z = le+U*c-ax, ZW+q*c-az; o.append(np.c_[ax+X*np.cos(t)-Z*np.sin(t), np.full(len(U), float(y)), az+X*np.sin(t)+Z*np.cos(t)])
    return o
def smin(a, b, k): h = np.maximum(k-np.abs(a-b), 0)/k; return np.minimum(a, b)-h**3*k/6      # 매끈한 합 (k mm 안에서만 섞임)
def smax(a, b, k): return -smin(-a, -b, k)
def _ell(u, v, a, h): k1 = np.sqrt((u/a)**2+(v/h)**2)+1e-9; k2 = np.sqrt((u/a**2)**2+(v/h**2)**2)+1e-9; return k1*(k1-1)/k2      # 타원까지 거리 (어림)
def _tab(T): from scipy.interpolate import PchipInterpolator as Q; T = np.array(T, float); f = [Q(T[:,0], T[:,i]) for i in range(1, T.shape[1])]; return lambda x: [g(np.clip(x, T[0,0], T[-1,0])) for g in f]
TAIL_PV = (890., 0., 52.)      # V 꼬리 붙임각 회전 중심 (cad/wingtail 과 같음)
TUBE = dict(x0=222., z0=77., x1=895., z1=52., R=14.)
def tube_z(x): return TUBE['z0']+(TUBE['z1']-TUBE['z0'])*(x-TUBE['x0'])/(TUBE['x1']-TUBE['x0'])
# 코: x, 반폭, 가운데 z, 위 높이, 아래 깊이. 앞 = Ø53 원 (모터 Ø43 + 바람길 3 + 벽 2), 뒤 = 몸통 속으로 사라짐
NOSE = [(-98, 26.5, 69, 26.5, 26.5), (-88, 26.5, 69, 26.5, 26.5), (-78, 28.4, 69, 26.8, 26.4), (-66, 33, 69.3, 28, 26.3), (-46, 44, 70, 29.3, 26.6), (-20, 61, 71, 31, 27.6), (5, 76, 72, 31.5, 28), (40, 88, 73, 30, 26), (80, 90, 74, 22, 18), (120, 80, 74, 6, 4)]
# 등줄기: x, 반폭, 관 가운데에서 위 높이, 아래 깊이. GPS (x 370) 를 품고 관 위 Ø32 고리로 끝남
SPINE = [(150, 18, 2, 2), (190, 26, 14, 6), (240, 33, 22, 12), (290, 35, 26.5, 14.5), (330, 34, 29, 16.2), (370, 31, 29.6, 16.8), (400, 27, 27.2, 16.8), (440, 20.5, 20.5, 16.4), (480, 16.6, 16.6, 16), (520, 16, 16, 16)]
SPINE_END, POD_X = 512., (834., 1003.)
POD = [(834, 15.7), (842, 16.2), (858, 18), (885, 20), (925, 19.2), (945, 16.5), (965, 12.5), (985, 8), (1003, 4)]      # 꼬리 가운데 블록: x, 반지름
SAD_Y = 98.      # 안장 덮개가 끝나는 y (그 밖은 맨 가로관)
_WT = {}
def _wing_tree(y0=-300., y1=300.):
    if (y0, y1) not in _WT:
        _W = _WT[y0,y1] = {}
        from scipy.spatial import cKDTree
        ys = np.arange(y0, y1+.1, 1.5); T = []; N = []
        tt = np.linspace(0, np.pi, 240); uu = (1-np.cos(tt))/2
        G_ = np.zeros((2, len(ys), 240, 3))
        for i, y in enumerate(ys):
            le, c, tc = at(y); a, b = foil(y, tc)
            for k, q in enumerate((a, b)): G_[k,i] = np.c_[le+uu*c, np.full(240, y), ZW+c*np.interp(tt, np.linspace(0, np.pi, 49), q)]
        for k in (0, 1): n = np.cross(np.gradient(G_[k], axis=1), np.gradient(G_[k], axis=0)); n /= np.linalg.norm(n, axis=2, keepdims=True)+1e-12; n *= np.sign(n[:,120:121,2:3])*(1 if k == 0 else -1); T.append(G_[k].reshape(-1, 3)); N.append(n.reshape(-1, 3))
        _W['P'] = np.vstack(T); _W['N'] = np.vstack(N); _W['T'] = cKDTree(_W['P']); Y = np.arange(max(0, y0), y1+1.); X = np.arange(-95, 395.); Z = np.array([[zlim(x, y) for x in X] for y in Y]); from scipy.interpolate import RegularGridInterpolator as R; _W['lo'] = R((Y, X), np.nan_to_num(Z[...,0], nan=999.), bounds_error=False, fill_value=999.); _W['hi'] = R((Y, X), np.nan_to_num(Z[...,1], nan=-999.), bounds_error=False, fill_value=-999.)
    return _WT[y0,y1]
def f_wing(p, rng=(-300., 300.)):      # 날개·몸통 겉면까지 거리 (밖 +)
    w = _wing_tree(*rng); D, I = w['T'].query(p, k=6, workers=3); k = 1/(D*D+.5); s = (((p[:,None]-w['P'][I])*w['N'][I]).sum(2)*k).sum(1)/k.sum(1); d, i = D[:,0], I[:,0]; q = np.c_[np.abs(p[:,1]), p[:,0]]; ins = (p[:,2] > w['lo'](q)) & (p[:,2] < w['hi'](q)); ins = np.where((d < 6) & (i%240 < 110), s < 0, ins);      # 앞전 쪽은 가까운 면의 방향으로 안팎을 가름
    f = np.where(d < 4, np.where(ins, -np.abs(s), np.where(s > 0, s, np.minimum(d, np.abs(s)+d*.0))), np.where(ins, -d, d))
    # 뒷전: 뾰족해서 가까운 점으로는 안팎이 떨림 -> 위·아래 면의 높이로 바로 셈. 몸통 (|y| < 110, 160 까지 서서히 0) 은 두께 1.2 mm 로 뭉툭하게 (인쇄 되는 두께)
    if not hasattr(f_wing, 'te'):
        from scipy.interpolate import RegularGridInterpolator as R; Y = np.arange(0, 201., 2); V = np.linspace(-.4, 0, 81); A = np.array([at(y)[:2] for y in Y]); Z = np.array([[zlim(l+c*(1+v)-1e-9, y) for v in V] for y, (l, c) in zip(Y, A)]); f_wing.te = (Y, A, R((Y, V), Z[...,0]), R((Y, V), Z[...,1]))
    Y, A, lo, hi = f_wing.te; ay = np.abs(p[:,1]); le, c = np.interp(ay, Y, A[:,0]), np.interp(ay, Y, A[:,1]); v = (p[:,0]-le-c)/c; m = (ay < 200) & (v > -.14)
    if m.any():
        q = np.c_[ay[m], np.clip(v[m], -.4, 0)]; a, b = lo(q), hi(q); zc, hh = (a+b)/2, np.maximum((b-a)/2, .6*np.clip((160-ay[m])/50, 0, 1)); rd = np.minimum(hh, .55); g = (np.abs(p[m,2]-zc)-hh)*.985+rd; e = v[m]*c[m]+rd; n = np.hypot(np.maximum(g, 0), np.maximum(e, 0))+np.minimum(np.maximum(g, e), 0)-rd; t = np.clip((v[m]+.14)/.06, 0, 1)*np.clip((200-ay[m])/20, 0, 1); f[m] = f[m]*(1-t)+n*t
    return f
HUB = [(92, 1.5, 38, 2), (97, 6, 35, 4.5), (104, 11, 31.5, 7.5), (114, 16, 29, 10.8), (126, 18.6, 27.3, 12.2), (145, 19, 27, 12.4), (270, 19, 27, 12.4), (288, 18.4, 27.3, 12.2), (302, 15.5, 29.4, 10.6), (318, 10.5, 32.5, 8), (336, 6, 36.5, 5.5), (354, 2.6, 41, 2.8), (358, 1.5, 42, 2)]      # 붐 허브의 ESC 배: x, 반폭, 가운데 z, 반높이 (ESC 68 x 25 x 8.7, z 22~31 을 품음)
HUB_X, HUB_Y = (94., 356.), (355., 411.)      # 허브 앞뒤 끝, 날개에서 떼어 내는 두 면 (안쪽 355 는 선이 내려가는 통로 때문에 371 에서 옮김)
def f_hub(p, by=391., eps=0.):
    """붐 허브 겉면 (오른쪽, 밖 +): 붐관을 감싼 소매 + ESC 배 + 날개. y 411 부터 밖은 날개 그대로 (고정). 붐관 Ø25 는 앞뒤로 뚫고 나감. 안쪽 볼 (y 369 까지) 속으로 선이 붐관 옆을 지나 내려감"""
    a0, a1 = HUB_X; x, y, z = p.T; w = f_wing(p, (338., 426.))+eps; a, zc, h = _H(x); b = np.maximum(_ell(y-by, z-zc, a, h), np.maximum(a0-1-x, x-a1-1)); u = np.clip(np.minimum((x-a0)/45, (a1-x)/60), 0, 1); u = u*u*(3-2*u); rs = 15.2+1.4*u
    k = np.clip(np.minimum((x-a0)/20, (a1-x)/45), 0, 1); k = k*k*(3-2*k); d = y-by; d = np.where(d < 0, d/(1+.45*k), d)      # 안쪽만 부풀림
    s = smax(np.hypot(d, z-48)-rs, np.maximum(a0-x, x-a1), 1.2)
    n = np.maximum(np.maximum(np.abs(d)-(rs-1.6), np.abs(z-49)-19), 0*x); n = np.maximum(n, (np.maximum(np.maximum(158-x, x-312), 0))*.45); n2 = np.maximum(np.maximum(np.abs(d)-(rs-1.2)*k, np.abs(z-37)-11), np.maximum(108-x, x-306)*.6); c = smin(smin(smin(s, b, 12.), n, 10.), n2, 8.); c = smax(c, np.maximum(a0-x, x-a1), 1.); m = np.minimum(w, c); t = np.clip((411-y)/8, 0, 1)*np.clip((y-HUB_Y[0])/8, 0, 1); return m+(smin(w, c, 16.)-m)*t*t*(3-2*t)      # n = 소매와 날개를 잇는 등뼈
def f_loft(p, tab, zc=None):
    if zc is None: a, z, h, b = tab(p[:,0])
    else: a, h, b = tab(p[:,0]); z = zc(p[:,0])
    v = p[:,2]-z; return _ell(p[:,1], v, a, np.where(v > 0, h, b))
SADDLE = [(0, 44), (46, 44), (72, 33), (98, 18)]      # 안장 덮개: |y|, 앞뒤 반길이. 볼트 (y 41, x ±36) 를 덮음
_N, _S, _P, _H, _SW = (_tab(t) for t in (NOSE, SPINE, POD, HUB, SADDLE))
def f_center(p, hoop=None, eps=0., lip=True):
    """가운데 몸통 겉면 (밖 +): 날개·몸통 + 코 + 등줄기 + 다리 안장, 모두 매끈하게 섞음. eps = 순수 날개 면을 이만큼 안으로 (그림에서 두 면이 겹치지 않게). lip=False 면 x -90 에서 자르고 모터 구멍을 안 팜 (그림용: 입술은 따로 돌려 그림)"""
    x, y, z = p.T; f = f_wing(p)+(eps(p) if callable(eps) else eps); n = f_loft(p, _N); n = np.maximum(n, x-118); f = smin(f, n, 18.); s = f_loft(p, _S, tube_z); s = np.maximum(s, 152-x); f = smin(f, s, 20.)
    if hoop:
        for bx, bz in zip(hoop['bar_x'], hoop['bar_z']):
            R = hoop['bar'][0]/2+2; w = _SW(np.abs(y))[0]; t = np.clip((np.abs(y)-50)/(SAD_Y-50), 0, 1); t = t*t*(3-2*t); ax, az = w*(1-t)+R*t, 13+(R-13)*t; q = smax(_ell(x-bx, z-bz, ax, az), np.abs(y)-SAD_Y, 4.); f = smin(f, q, 20.)
    f = smax(smax(f, -98-x, 3.), x-SPINE_END, 2.5) if lip else np.maximum(np.maximum(f, -90-x), x-SPINE_END+10)
    # 모터 자리 (앞이 열린 Ø49) 와 바람 나가는 홈 두 개 (배 쪽)
    if lip: f = smax(f, -np.maximum(np.hypot(y, z-69)-24.5, x+51), 2.)
    f = smax(f, -((np.sqrt(((x+30)/17)**2+((np.abs(y)-17)/8)**2+((z-41)/7)**2)-1)*7), 4.); return f
_F2 = {}
def f_vpanel(p, T, eps=0., root=0):      # V 판 (NACA0010) 까지 거리 어림, 양쪽
    if not _F2:
        from scipy.spatial import cKDTree; from scipy.interpolate import RegularGridInterpolator as R
        u = (1-np.cos(np.linspace(0, np.pi, 1600)))/2; t = .5*(.2969*np.sqrt(u)-.126*u-.3516*u*u+.2843*u**3-.1036*u**4); X = np.linspace(-.3, 1.3, 1200); V = np.linspace(0, .5, 500); q = np.stack(np.meshgrid(X, V, indexing='ij'), -1).reshape(-1, 2); d = cKDTree(np.c_[u, t]).query(q)[0]; ins = (q[:,0] > 0) & (q[:,0] < 1) & (q[:,1] < np.interp(q[:,0], u, t)); _F2['f'] = R((X, V), np.where(ins, -d, d).reshape(1200, 500), bounds_error=False, fill_value=.5)
    a = np.radians(T['inc']); v = np.array(TAIL_PV); q = p-v; p = np.c_[np.cos(a)*q[:,0]-np.sin(a)*q[:,2], q[:,1], np.sin(a)*q[:,0]+np.cos(a)*q[:,2]]+v      # 붙임각 -1도 (앞이 내려감) 을 되돌림
    g = np.radians(T['G']); r = np.abs(p[:,1])*np.cos(g)+(p[:,2]-T['z'])*np.sin(g); n = -np.abs(p[:,1])*np.sin(g)+(p[:,2]-T['z'])*np.cos(g); s = np.clip(r/T['b'], 0, 1); x0, c = T['xr']+(T['xt']-T['xr'])*s, T['cr']+(T['ct']-T['cr'])*s
    u = (p[:,0]-x0)/c; return np.maximum(_F2['f'](np.c_[u, np.abs(n)/c])*c+eps*(1+np.clip((u-.8)/.1, 0, 1)*np.clip((r-27)/5, 0, 1)*14)-root*(.6*np.clip((u-.8)/.12, 0, 1)*(k := np.clip((47-r)/10, 0, 1))+.5*np.clip((u-.95)/.05, 0, 1)*(1-k)), -r)      # root=1: 뿌리 블록 쪽 뒷전은 두께 1.2 mm, w 47 에서는 A 의 판과 같은 1.0 mm
def f_pod(p, T, eps=0.):      # 꼬리 가운데 블록 + V 판 뿌리 (r < 48) 를 둥글게 이음
    x, y, z = p.T; r = _P(x)[0]; zc = np.where(x < TUBE['x1'], tube_z(x), TUBE['z1']); f = (np.hypot(y, z-zc)-r); f = smax(f, POD_X[0]-x, 2.5); f = smax(f, x-POD_X[1], 5.); g = np.radians(T['G']); rr = np.abs(y)*np.cos(g)+(z-T['z'])*np.sin(g); v = f_vpanel(p, T, 2*eps, 1); w = np.clip((rr-26)/21, 0, 1); w = w*w*(3-2*w); m = np.minimum(f, v); return np.maximum(m+(smin(f, v, 16.)-m)*(1-w), rr-48)      # 둥근 살은 w 26~47 에서 서서히 0 이 되어 V 판과 딱 맞음
def mesh(f, lo, hi, h, proj=3):
    """겉면 -> 닫힌 삼각형 그물 (꼭짓점을 진짜 면으로 옮김). 돌려줌: 점, 삼각형, 바깥 방향"""
    from skimage.measure import marching_cubes; ax = [np.arange(a, b+h, h) for a, b in zip(lo, hi)]; g = np.stack(np.meshgrid(*ax, indexing='ij'), -1); s = g.shape[:3]; F = f(g.reshape(-1, 3)).reshape(s); V, T, _, _ = marching_cubes(np.pad(F, 1, constant_values=9.), 0., spacing=(h,)*3); V = V-h+np.array(lo)
    def grad(V, e=.4): return np.stack([(f(V+d)-f(V-d))/(2*e) for d in np.eye(3)*e], 1)
    for _ in range(proj): n = grad(V); q = (n**2).sum(1, keepdims=True)+1e-6; st = -f(V)[:,None]*n/q; L = np.linalg.norm(st, axis=1, keepdims=True); V = V+st*np.minimum(1, h*.5/np.maximum(L, 1e-9))
    n = grad(V, 1.2); n /= np.linalg.norm(n, axis=1, keepdims=True)+1e-9; return V, T, n
