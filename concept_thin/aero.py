"""AVL (비점성) 중립점·트림. 날개+몸통 = 한 양력면, V 꼬리 2판 (조종면 = 뒤 30 %). 붐·멈춘 프롭·점성·몸통 두께 효과 없음."""
import subprocess, re, tempfile, pathlib, numpy as np, geom as G
AVL = 'C:/Users/a3162/Documents/GitHub/tiltrotor/tiltrotor/bin/avl.exe'
WASH = -2.0      # 끝 비틀림 (y 408 → 1000), 옛 날개와 같음
def write(d, P, cg, tail=True, ST=G.ST):
    S, mac, _ = G.ref(ST); L = ['THIN', '0.05', '0 0 0', f'{S} {mac} 2000', f'{cg[0]} 0 {cg[1]}', '0.0', 'SURFACE', 'W', '12 1.0 44 1.0', 'YDUPLICATE', '0']
    for i, y in enumerate((0,22,45,70,95,125,155,190,225,265,310,408.75,560,700,960,1000)):
        le, c, tc = G.at(y, ST); a, b = G.foil(y, tc); f = np.vstack([np.c_[G.U, a][::-1], np.c_[G.U, b][1:]]); np.savetxt(d/f's{i}.dat', f, '%.6f', header=f's{i}', comments='')
        L += ['SECTION', f'{le} {y} {G.ZW} {c} {WASH*max(0,(y-408.75)/591.25):.4f}', 'AFILE', f's{i}.dat']
    if tail:
        T = P['tail']; g = np.radians(T['G']); L += ['SURFACE', 'V', '10 1.0 20 1.0', 'YDUPLICATE', '0', 'ANGLE', f"{T['inc']*np.cos(g):.4f}"]      # inc 는 비행기 y 축 둘레. AVL 은 판 축 둘레라 cos (위로 든 각) 를 곱함
        for s, x, c in ((0, T['xr'], T['cr']), (T['b'], T['xt'], T['ct'])): L += ['SECTION', f"{x} {s*np.cos(g)} {T['z']+s*np.sin(g)} {c} 0", 'NACA', '0010', 'CONTROL', 'elev 1.0 0.7 0 0 0 1']
    (d/'a.avl').write_text('\n'.join(L)+'\n'); return S, mac
def call(d, cmd):
    o = subprocess.run([AVL], cwd=d, input='LOAD a.avl\nOPER\n'+cmd+'X\nST\n\n\nQUIT\n', capture_output=True, text=True, timeout=60, creationflags=0x08000000).stdout
    g = lambda k: float(re.findall(k+r'\s*=\s*([-\d.]+)', o)[-1]); r = dict(al=g('Alpha'), CL=g('CLtot'), Cm=g('Cmtot'), CLa=g('CLa'), Cma=g('Cma'), np=g('Xnp'), Cnb=float(re.findall(r'Cnb\s*=\s*([-\d.]+)', o)[0]), Clb=g('Clb'), CDi=g('CDind'), e=g(' e'))
    m = re.findall(r'elev\s*=\s*([-\d.]+)', o); r['de'] = float(m[-1]) if m else 0.; return r
def neutral(P, cg, ST=G.ST):
    with tempfile.TemporaryDirectory() as t:
        d = pathlib.Path(t); write(d, P, cg, ST=ST); a = call(d, 'A A 2\n'); write(d, P, cg, False, ST); w = call(d, 'A A 2\n')
    # 꼬리 효율 0.9 (몸통·날개 뒤 느린 공기, 가정): 꼬리가 더하는 CLa, Cma 만 0.9 배
    cla = w['CLa']+.9*(a['CLa']-w['CLa']); cma = w['Cma']+.9*(a['Cma']-w['Cma']); _, mac, _ = G.ref(ST)
    return dict(np_avl=a['np'], np_wing=w['np'], np_eta09=cg[0]-cma/cla*mac, CLa=a['CLa'], CLa_w=w['CLa'], Cma=a['Cma'], Cma_w=w['Cma'], Cnb=a['Cnb'], Clb=a['Clb'])
def trim(P, cg, CL, cm_thrust=0., ST=G.ST):
    with tempfile.TemporaryDirectory() as t:
        d = pathlib.Path(t); write(d, P, cg, ST=ST); return call(d, f'A C {CL}\nD1 PM {-cm_thrust}\n')
def eta(n, cg, e, mac): return cg[0]-(n['Cma_w']+e*(n['Cma']-n['Cma_w']))/(n['CLa_w']+e*(n['CLa']-n['CLa_w']))*mac      # 꼬리 효율 e 일 때 중립점
def roll(P, cg, ST=G.ST):      # 에일러론 (y a~b, 뒤 25 %) 옆굴림 힘
    with tempfile.TemporaryDirectory() as t:
        d = pathlib.Path(t); write(d, P, cg, ST=ST); f = d/'a.avl'; L = f.read_text().split('\n'); a, b, h = P['ail']; o = []; w = True; i = 0
        while i < len(L):
            if L[i] == 'V': w = False
            o.append(L[i])
            if w and L[i].startswith('s') and L[i].endswith('.dat') and a <= float(o[-3].split()[1]) <= b: o.append(f'CONTROL\nail 1.0 {h} 0 0 0 -1')
            i += 1
        f.write_text('\n'.join(o)); s = subprocess.run([AVL], cwd=d, input='LOAD a.avl\nOPER\nA A 3\nX\nST\n\n\nQUIT\n', capture_output=True, text=True, timeout=60, creationflags=0x08000000).stdout
    n = re.findall(r'(ail|elev)\s+d0?(\d)', s); k = [q[1] for q in n if q[0] == 'ail'][0]; return dict(Cld=abs(float(re.findall(r'Cl(?:tot)?d0?'+k+r'\s*=\s*([-\d.]+)', s)[0]))*57.2958, Clp=float(re.findall(r'Clp\s*=\s*([-\d.]+)', s)[0]))
