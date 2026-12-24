"""공력 연구 공용: 자원 제한, 기체 치수, UIUC 실험 읽기, AVL·XFOIL 부르기, 비선형 양력선.
단위 m, 라디안은 이름에 rad. 좌표 = 페이지 좌표 (x 뒤로, y 오른쪽, z 위, 배 밑 z 0). 무게중심 자리 '코끝에서' = x + 0.06375."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(k, '2')
import sys, json, pathlib, subprocess, datetime, shutil, tempfile, numpy as np
try:
    import psutil; _p = psutil.Process(); _p.cpu_affinity([0, 1, 2, 3, 4, 5]); _p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
except Exception: pass
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parent.parent; RES = HERE/'results'; FIG = HERE/'fig'; WORK = HERE/'_work'; DL = HERE/'_dl'
AN = pathlib.Path(r'C:\Users\a3162\Desktop\비행기\design\analysis\tools'); AVL = AN/'avl352.exe'; XF = AN/'xfoil699/xfoil.exe'
NOWIN = 0x08000000; RHO, NU, G = 1.225, 1.46e-5, 9.80665
PG = json.loads((ROOT/'results_2m/page_2m.json').read_text(encoding='utf8'))[0]
W = dict(b=2.0, c=.204, S=.408, xle=.146625, z=.078, inc=2., wash=-2., yk=.40875)      # 날개: 직사각, 뿌리 +2도, y 0.409 부터 끝 -2도 (끝 = 0도), 상반각 0
T = dict(G=42., c=.140, s=.340, xte=.990, z=.0465, hf=.30, s0=.040)      # V 꼬리 NACA0010 붙임각 0
AIL = dict(y0=.550, y1=.970, h=.75, max=20.); RV = dict(h=.70, max=25.)
M0 = dict(m=6.938, xcg=.2798-.06375, zcg=.0574, src='vtol-design-lab-legs SPAN_2000_REPORT 21절 (12-25) 6938 g / 279.8 mm; 높이 57.4 mm = cg_z_2m.json (12-24)')
FOIL = np.array(PG['foil'])
def stamp(**k):
    g = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=ROOT, capture_output=True, text=True, creationflags=NOWIN).stdout.strip()
    return dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=g, tool=pathlib.Path(sys.argv[0]).name, **k)
def save(name, d): (RES/name).write_text(json.dumps(d, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o)), encoding='utf8')
# ---- UIUC Vol 3 (DRG 형식)
def uiuc(name, vol=3, kind='DRAG'):
    L = (DL/f'vol{vol}/volume0{vol}/{kind}0{vol}.TXT').read_text(errors='replace').splitlines(); i = L.index(name); out = []
    while i < len(L):
        i += 1
        if L[i].startswith('File '+name): break
        if L[i].startswith('Average Reynolds'):
            Re = float(L[i+1]); n = int(L[i+3]); R = np.array([[float(v) for v in q.split()[:3]] for q in L[i+5:i+5+n]]); out.append((Re, R)); i += 4+n
    m = {}      # 같은 Re 나눠 잰 것 합침
    for Re, R in out: m.setdefault(int(round(Re/1e5)*1e5) if Re > 8e4 else 60000, []).append(R)
    return {k: np.vstack(v)[np.argsort(np.vstack(v)[:, 0])] for k, v in m.items()}
# ---- XFOIL
def xfoil(coords, Re, als, ncrit=9, xtr=None, naca=None, M=0., flap=None, tmo=60):
    t = pathlib.Path(tempfile.mkdtemp(dir=WORK)); s = ['PLOP', 'G F', '']
    if naca: s += [f'NACA {naca}']
    else: np.savetxt(t/'f.dat', coords, '%.6f', header='F', comments=''); s += ['LOAD f.dat']
    s += ['PPAR', 'N 200', '', '']
    if flap: s += ['GDES', f'FLAP {flap[0]} 999 0.5 {flap[1]}', 'EXEC', '', 'PANE']
    s += ['OPER', f'VISC {Re:.0f}', f'MACH {M}', 'ITER 150', 'VPAR', f'N {ncrit}']+([f'XTR {xtr[0]} {xtr[1]}'] if xtr else [])+['', 'PACC', 'p.txt', '']
    up = [a for a in als if a >= 0]; dn = [a for a in als if a < 0][::-1]
    s += [f'ALFA {a:.3f}' for a in up]+['INIT']+[f'ALFA {a:.3f}' for a in dn]+['PACC', '', 'QUIT', '']
    try: subprocess.run([str(XF)], cwd=t, input='\n'.join(s), text=True, capture_output=True, timeout=tmo, creationflags=NOWIN)
    except subprocess.TimeoutExpired: pass
    R = []
    if (t/'p.txt').exists():
        for q in (t/'p.txt').read_text().splitlines()[12:]:
            try: v = [float(x) for x in q.split()]; R.append([v[0], v[1], v[2], v[4], v[5], v[6]])
            except Exception: pass
    shutil.rmtree(t, ignore_errors=True); R = np.array(R).reshape(-1, 6); return R[np.argsort(R[:, 0])]      # a cl cd cm xtr_u xtr_l
# ---- AVL
def avl_text(w=W, t=T, ref=None, tail=True, wing=True, foil=True, tail_inc=0., nc=12, ns=36):
    xr, zr = ref or (M0['xcg'], M0['zcg']); c, b2 = w['c'], w['b']/2; ct = w.get('ct', c)
    L = ['Q', '0.0', '0 0 0', f"{w['S']} {c} {w['b']}", f'{xr} 0 {zr}', '0.0']; A = AIL
    if wing:
        L += ['SURFACE', 'Wing', f'{nc} 1.0 {ns} 1.0', 'YDUPLICATE', '0.0']; z2 = lambda y: w['z']+y*np.tan(np.radians(w.get('dih', 0)))
        ys = sorted({0., w['yk'], A['y0'], A['y1'], b2})
        for y in ys:
            tw = w['inc']+w['wash']*max(0, (y-w['yk'])/(b2-w['yk'])); cy = c+(ct-c)*max(0, (y-w['yk'])/(b2-w['yk'])); x = w['xle']+.25*(c-cy)
            L += ['SECTION', f'{x:.6f} {y:.6f} {z2(y):.6f} {cy:.6f} {tw:.5f}']+(['AFILE', 'sd.dat'] if foil else [])
            if A['y0'] <= y <= A['y1']: L += ['CONTROL', f"ail -1.0 {A['h']} 0 0 0 -1.0"]
    if tail:
        g = np.radians(t['G']); L += ['SURFACE', 'VR', f'{nc} 1.0 20 1.0', 'YDUPLICATE', '0.0']; ct = t['c']
        for s in (0., t['s0'], t['s']):
            L += ['SECTION', f"{t['xte']-ct:.6f} {s*np.cos(g):.6f} {t['z']+s*np.sin(g):.6f} {ct:.6f} {tail_inc:.5f}", 'NACA', '0010']
            if s >= t['s0']: L += ['CONTROL', f"ele 1.0 {t.get('hx', RV['h'])} 0 0 0 1.0", 'CONTROL', f"rud -1.0 {t.get('hx', RV['h'])} 0 0 0 -1.0"]
    return '\n'.join(L)+'\n'
def avl(text, cases, sd=FOIL):
    """cases: [dict(a=, b=, p=, q=, r=, ail=, ele=, rud=, cm0='ele'?)] -> [dict(...)]. p,q,r = 무차원 pb/2V, qc/2V, rb/2V."""
    t = pathlib.Path(tempfile.mkdtemp(dir=WORK)); np.savetxt(t/'sd.dat', sd, '%.6f', header='SD7062', comments=''); (t/'a.avl').write_text(text); C = ['PLOP', 'G F', '', 'LOAD a.avl', 'OPER']
    ctl = [q for q in ('ail', 'ele', 'rud') if f'\n{q} ' in text]; order = []      # AVL 이 읽은 차례
    for l in text.splitlines():
        for q in ctl:
            if l.startswith(q+' ') and q not in order: order.append(q)
    for i, c in enumerate(cases):
        C += [f"A A {c.get('a', 0)}" if 'cl' not in c else f"A C {c['cl']}", f"B B {c.get('b', 0)}", f"R R {c.get('p', 0)}", f"P P {c.get('q', 0)}", f"Y Y {c.get('r', 0)}"]
        for j, q in enumerate(order): C += [f"D{j+1} PM 0" if c.get('trim') == q else f"D{j+1} D{j+1} {c.get(q, 0)}"]
        C += ['X', 'ST', f's{i}.txt', 'FN', f'n{i}.txt', 'FS', f'f{i}.txt']
    C += ['', 'QUIT', '']; o = subprocess.run([str(AVL)], cwd=t, input='\n'.join(C), text=True, capture_output=True, timeout=300, creationflags=NOWIN); out = []
    import re
    for i, c in enumerate(cases):
        s = (t/f's{i}.txt').read_text(); r = {k: float(v) for k, v in re.findall(r"([A-Za-z][\w/']*)\s*=\s*(-?\d*\.?\d+(?:[EeDd][+-]?\d+)?)", s)}; r['order'] = order; r['raw'] = s; r['fn'] = (t/f'n{i}.txt').read_text(); r['fs'] = (t/f'f{i}.txt').read_text(); out.append(r)
    shutil.rmtree(t, ignore_errors=True); return out
# ---- 비선형 양력선 (직사각에 가까운 곧은 날개, 앞뒤 곧은 자락 소용돌이)
class LLT:
    def __init__(s, b, cfun, twfun, n=60):
        th = np.linspace(np.pi, 0, n+1); ye = b/2*np.cos(th); tm = (th[1:]+th[:-1])/2; s.y = b/2*np.cos(tm); s.dy = np.diff(ye); s.c = np.array([cfun(abs(v)) for v in s.y]); s.tw = np.array([twfun(abs(v)) for v in s.y]); s.S = float((s.c*s.dy).sum()); s.b = b
        s.A = (1/(s.y[:, None]-ye[None, :-1])-1/(s.y[:, None]-ye[None, 1:]))/(4*np.pi)      # w (아래) = A·Γ. 끝면 소용돌이 둘
        s.A = -s.A if s.A[n//2, n//2] < 0 else s.A; 
        d = s.c[:, None]/2; u, v = s.y[:, None]-ye[None, :-1], s.y[:, None]-ye[None, 1:]; hu, hv = np.hypot(d, u), np.hypot(d, v)
        s.B = ((u/hu-v/hv)/d+(1+d/hu)/u-(1+d/hv)/v)/(4*np.pi)-np.eye(n)/(np.pi*s.c)      # Weissinger: 3/4 시위에서 본 내리흐름 - 2D 몫 (양력선이 4 % 크게 내던 것 고침)
        s.P = np.linalg.inv(np.eye(n)+np.pi*s.c[:, None]*s.B)      # 앞처리: cl 기울기 2π 로 본 해
    def solve(s, a, clf, V=1., x0=None, da=None, it=400, rel=.5, tol=1e-6):
        g = np.zeros_like(s.y) if x0 is None else x0.copy()
        for k in range(it):
            ai = np.degrees(s.B@g/V); ae = a+s.tw+(0 if da is None else da)-ai; cl = clf(ae, s.y); gn = .5*V*s.c*cl; e = np.abs(gn-g).max(); g += rel*(s.P@(gn-g))
            if e < tol: break
        ai = np.degrees(s.B@g/V); ae = a+s.tw+(0 if da is None else da)-ai; cl = 2*g/V/s.c; aT = s.A@g/V; w = s.c*s.dy/s.S
        return dict(CL=float((cl*w).sum()), CDi=float((cl*aT*w).sum()), cl=cl, ae=ae, ai=ai, aT=np.degrees(aT), g=g, w=w, res=float(e), it=k)
def polar_exp(clean=True):
    """SD7062 UIUC 실험 극곡선 -> {Re: (a, cl, cd)}. 받음각 -5.4 ~ 14.7 (매끈) / 11.6 (거칠게)."""
    return uiuc('SD7062B.DRG' if clean else 'SD7062BT.DRG')
def extend90(a, cl, cd, AR, cdmax=None, cl0a=None):
    """Viterna-Corrigan 으로 실속 뒤 ~90도 (Viterna & Janetzke, NASA TM-82944). 음의 쪽 = 거울 x 0.7. a 도. 잇는 점 = 마지막 자료."""
    cm = cdmax or 1.11+.018*AR; a0, cs, ds = np.radians(a[-1]), cl[-1], cd[-1]; A1 = cm/2; A2 = (cs-cm*np.sin(a0)*np.cos(a0))*np.sin(a0)/np.cos(a0)**2; B2 = (ds-cm*np.sin(a0)**2)/np.cos(a0)
    x = np.radians(np.arange(np.ceil(a[-1])+1, 91, 1.)); up = np.c_[np.degrees(x), A1*np.sin(2*x)+A2*np.cos(x)**2/np.sin(x), cm*np.sin(x)**2+B2*np.cos(x)]
    y = np.radians(np.arange(-90, np.floor(a[0])-7, 1.)); n = -y; dn = np.c_[np.degrees(y), -.7*(A1*np.sin(2*n)+A2*np.cos(n)**2/np.sin(n)), cm*np.sin(n)**2+B2*np.cos(n)]
    return np.vstack([dn, np.c_[a, cl, cd], up])
