"""가운데 몸통 겉 압력: 세 자리 (y 40, 70, 100; 40 안쪽은 앞에 모터 통, 뒤에 꼬리관이 있어 날개꼴이 아니므로 40 의 값을 씀) 단면을 XFOIL 로 (2차원, 안전한 쪽) -> out/pressure.json.  python pressure.py
경우: 100 km/h 수평 (트림 받음각), 45도 기울임 (1.41 g), 돌풍 7.6 m/s 위 (날개와 같음: 실속에서 막혀 3.43 g), 돌풍 아래 (-1.71 g). 받음각은 layout.json 의 AVL 트림 (70, 80, 95 km/h) 에서 CL 에 곧게 맞춤. 받음각이 커서 안 풀리면 풀린 가장 큰 값. 다리, 붐, 프롭 바람은 안 셈"""
import subprocess, tempfile, shutil, sys, datetime; from body_lib import *
XF = pathlib.Path('C:/Users/a3162/Desktop/비행기/design/analysis/tools/xfoil699'); XF = next(XF.rglob('xfoil.exe')); Y = (40., 70., 100.); V = 100/3.6
R = LAY['result']; t = R['trim']; a1, a0 = np.polyfit([q['CL'] for q in t], [q['alpha'] for q in t], 1); CL1 = R['wing_loading_g_dm2']*9.81/10/(.5*1.225*V*V); W_ = json.load(open(CT/'cad/wingtail/out/wing_loads.json', encoding='utf8')); ng = W_['gust']['7.6']; CASE = {'수평 1 g': 1., '45도 기울임 1.41 g': 2**.5, f"위 돌풍 7.6 m/s ({ng} g, 실속에서 {W_['stall_g']} g)": min(ng, W_['stall_g']), f'아래 돌풍 7.6 m/s ({2-ng:.2f} g)': 2-ng}
def outline(y):      # 앞에서 뒤까지 위, 아래 높이
    xs = np.r_[np.arange(-110, 45, .5), np.arange(45, 520, 2.)]; z = np.arange(35, 115, .1); o = []
    for x in xs: f = F(np.c_[np.full(len(z), x), np.full(len(z), y), z]); i = np.flatnonzero(f <= 0); o.append((x, z[i[-1]], z[i[0]]) if len(i) else (x, np.nan, np.nan))
    o = np.array(o); return o[~np.isnan(o[:, 1])]
def strips(n):      # AVL 띠 양력: 날개+몸통이 n g 를 들 때 y 마다 단면 cl (3차원)
    sys.path.insert(0, str(CT)); import aero as A, re; S_, _, _ = G.ref(G.ST); m = R['mass']/1e3
    with tempfile.TemporaryDirectory() as t: d = pathlib.Path(t); A.write(d, LAY['inputs'], (R['cg'][0], R['cg'][-1])); s = subprocess.run([A.AVL], cwd=d, input=f"LOAD a.avl\nOPER\nA C {n*m*9.81/(.5*1.225*V*V*S_/1e6):.4f}\nD1 PM 0\nX\nFS\n\n\nQUIT\n", capture_output=True, text=True, timeout=60, creationflags=0x08000000).stdout
    if '--raw' in sys.argv: open(OUT/'try_avl.txt','w').write(s)
    q = []
    for l in s[s.index('Strip Forces referred'):].split('\n'):
        v = l.split()
        if len(v) >= 10 and v[0].isdigit(): q.append((float(v[2]), float(v[4]), float(v[6])/float(v[4]) if '*' not in v[6] else float(v[9])))
        elif q and l.strip() and not v[0].isdigit(): break
    q = np.array([a for a in q if 0 < a[0] < 1000]); q = q[np.argsort(q[:, 0])]; o = lambda y: float(np.interp(y, q[:, 0], q[:, 2])); L = 2*np.trapezoid(np.r_[q[0, 1]*q[0, 2], q[:, 1]*q[:, 2]], np.r_[0, q[:, 0]])*.5*1.225*V*V/1e6; o.sum = round(float(L/(n*m*9.81)), 3); o.n = len(q); o.y1 = float(q[-1, 0]); return o      # sum = 날개+몸통 띠를 다 더한 양력 / (n g x 무게)
def run(o, al, cl_=None):
    c = o[-1, 0]-o[0, 0]; x0 = o[0, 0]; zm = (o[0, 1]+o[0, 2])/2; ze = (o[-1, 1]+o[-1, 2])/2; g = lambda z: (z-zm)/c; X = (o[:, 0]-x0)/c; gap = (o[-1, 1]-o[-1, 2])/c
    P = np.r_[np.c_[X[::-1], g(o[::-1, 1])], np.c_[X[1:], g(o[1:, 2])]]; d = pathlib.Path(tempfile.mkdtemp()); shutil.copy(XF, d/'xfoil.exe'); (d/'s.dat').write_text('s\n'+'\n'.join(f'{a:.6f} {b:.6f}' for a, b in P))
    A = np.linspace(0, al, int(abs(al)/.5)+2) if cl_ is None else np.linspace(.3, cl_, int(abs(cl_-.3)/.05)+2); CM = 'ALFA' if cl_ is None else 'CL'; cmd = f'PLOP\nG F\n\nLOAD s.dat\nPPAR\nN 200\n\n\nOPER\nVISC {V*c/1e3/1.5e-5:.0f}\nITER 100\n'+''.join(f'{CM} {b:.3f}\nCPWR c{k}.txt\n' for k, b in enumerate(A))+'\nQUIT\n'
    try: s = subprocess.run([d/'xfoil.exe'], cwd=d, input=cmd, capture_output=True, text=True, timeout=300, creationflags=0x08000000).stdout
    except subprocess.TimeoutExpired as e: s = (e.stdout or b'').decode(errors='ignore')
    B = [b for b in s.split('OPERv') if ' CL =' in b]; good = [k for k, b in enumerate(B) if 'Convergence failed' not in b and (d/f'c{k}.txt').exists() and k < len(A)]; k = max(good); cl = B[k].rsplit('CL =', 1)[1].split()[0]; al_ = B[k].rsplit('a =', 1)[1].split()[0]; ok = k == len(A)-1; al = A[k]
    q = np.array([[float(v) for v in l.split()] for l in (d/f'c{k}.txt').read_text().split('\n')[1:] if len(l.split()) >= 2 and l.split()[0][0] in '-0123456789'])
    x, cp = q[:, 0]*c+x0, q[:, -1]; i = int(np.argmin(x)); up = np.array(sorted(zip(x[:i+1], cp[:i+1]))); lo = np.array(sorted(zip(x[i:], cp[i:]))); return up, lo, dict(alpha=float(al_), CL2d=float(cl), 그_받음각까지_풀림=ok, chord=round(c), gap=round(float(gap), 3))
if __name__ == '__main__':
    X = np.arange(-40, 391, 10.); O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), y=Y, x=X.tolist(), q100=.5*1.225*V*V, cases={}); S = {y: outline(y) for y in Y}
    for y in Y: print('단면', y, '앞', S[y][0].round(1), '뒤', S[y][-1].round(1), '두께', round(float((S[y][:, 1]-S[y][:, 2]).max()), 1))
    pr_ = [-35, 0, 50, 100, 150, 200, 250, 300, 350, 385]
    for k, n in CASE.items():
        al = a0+a1*CL1*n; cy = strips(n); O.setdefault('양력 합 / (n g 무게)', {})[k] = cy.sum; print(k, '띠 양력 합 / 필요한 양력', cy.sum, '띠', cy.n, '끝 y', cy.y1)
        for mode in ('2차원, 같은 받음각', '실제 양력 (AVL 띠) 에 맞춤'):
            c_ = O['cases'].setdefault(mode, {}); c_[k] = dict(n=round(n, 2), alpha=round(float(al), 2), top=[], bot=[], info=[])
            for y in Y: u, l, i = run(S[y], al, None if mode[0] == '2' else cy(y)); c_[k]['top'].append(np.interp(X, *u.T).round(3).tolist()); c_[k]['bot'].append(np.interp(X, *l.T).round(3).tolist()); c_[k]['info'].append(i); print(mode[:4], k, y, i, '위', np.interp(pr_, *u.T).round(2), '아래', np.interp(pr_, *l.T).round(2), flush=True)
    json.dump(O, open(OUT/'pressure.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
