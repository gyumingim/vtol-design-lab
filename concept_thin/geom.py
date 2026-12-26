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
