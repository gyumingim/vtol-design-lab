"""중립점·방향 안정을 페이지와 따로 다시 셈. python tools/aero_np.py <page_try 결과 json> [결과 json] [avl.exe]
① AeroSandbox VLM (날개 + 수평·수직 꼬리, 진짜 단면 캠버·비틀림) ② AVL (같은 모양, 다른 프로그램) ③ 몸통 항 = Munk (단면적 적분, 날개 앞은 그대로 · 뒤는 내리흐름) ④ 앞 프롭 항 (dCN/da 0.3).
길이 mm (페이지 좌표), 결과의 중립점은 진짜 코끝 기준 (+63.75). 공기 속도 60 km/h. 붐·관절·멈춘 리프트 프롭은 안 넣음 (가정)."""
import sys, json, pathlib, subprocess, tempfile, numpy as np, aerosandbox as asb
NOSE = 63.75; V = 60/3.6
def plane(d, tail=True):
    f = np.array(d['foil']); af = asb.Airfoil(name='sd', coordinates=f) if f[0][0] > .5 else asb.Airfoil(name='sd', coordinates=np.vstack([f]))
    c, b2, yk, W = d['cr']/1e3, np.sqrt(d['S']*100*.5625*d['AR'])/2/1e3 if 0 else d['in']['b']*7.5/2/1e3, d['kink']/1e3, 0
    s = lambda y, t: asb.WingXSec(xyz_le=[d['xw']/1e3, y, d['zw']/1e3], chord=c, twist=d['inc']+t, airfoil=af)
    ws = [asb.Wing(name='W', symmetric=True, xsecs=[s(0, 0), s(yk, 0), s(b2, d['wash'])])]
    if tail:
        n = asb.Airfoil('naca0010'); I = d['in']; ch, hb = I['hsC']*7.5e-3, I['hsB']*7.5e-3/2; cv, hv = I['vfC']*7.5e-3, I['vfH']*7.5e-3; xt = d['xTE']/1e3; z = d['zS']/1e3
        ws += [asb.Wing(name='H', symmetric=True, xsecs=[asb.WingXSec(xyz_le=[xt-ch, y, z], chord=ch, twist=d['hsI'], airfoil=n) for y in (0, hb)]),
               asb.Wing(name='V', symmetric=False, xsecs=[asb.WingXSec(xyz_le=[xt-cv, 0, zz], chord=cv, airfoil=n) for zz in (d['zTop']/1e3-hv, d['zTop']/1e3)])]
    return asb.Airplane(wings=ws, s_ref=2*b2*c, c_ref=c, b_ref=2*b2, xyz_ref=[(d['cg1']+d['cg2'])/2e3, 0, .06])
def vlm(d, tail=True, x0=2.):
    ap = plane(d, tail); r = {}
    for k, a, be in (('0', x0, 0), ('a', x0+2, 0), ('b', x0, 2)): r[k] = asb.VortexLatticeMethod(ap, asb.OperatingPoint(velocity=V, alpha=a, beta=be), spanwise_resolution=14, chordwise_resolution=8, run_symmetric_if_possible=False).run()
    da = np.radians(2); CLa = (r['a']['CL']-r['0']['CL'])/da; Cma = (r['a']['Cm']-r['0']['Cm'])/da; return dict(CLa=float(CLa), x=float(ap.xyz_ref[0]-Cma/CLa*ap.c_ref)*1e3, Cnb=float((r['b']['Cn']-r['0']['Cn'])/da), Clb=float((r['b']['Cl']-r['0']['Cl'])/da), CL0=float(r['0']['CL']), Cm0=float(r['0']['Cm']))
def avl(d, exe, tail=True, al=2.):
    ap = plane(d, tail); t = pathlib.Path(tempfile.mkdtemp()); f = np.array(d['foil']); np.savetxt(t/'sd.dat', f, '%.6f', header='SD7062', comments='')
    L = ['2M', '0.0', '0 0 0', f'{ap.s_ref} {ap.c_ref} {ap.b_ref}', f'{ap.xyz_ref[0]} 0 {ap.xyz_ref[2]}', '0.0']
    for w in ap.wings:
        L += ['SURFACE', w.name, '10 1.0 30 1.0']+(['YDUPLICATE', '0.0'] if w.symmetric else [])
        for x in w.xsecs: L += ['SECTION', ' '.join(f'{float(v):.6f}' for v in x.xyz_le)+f' {float(x.chord):.5f} {float(x.twist):.4f}']+(['AFILE', 'sd.dat'] if w.name == 'W' else ['NACA', '0010'])
    (t/'a.avl').write_text('\n'.join(L)+'\n'); o = subprocess.run([exe, 'a.avl'], cwd=t, input=f'OPER\na a {al}\nx\nst\nst.txt\n\n\nquit\n', text=True, capture_output=True, timeout=120, creationflags=0x08000000)
    s = (t/'st.txt').read_text(); g = lambda k: float(s.split(k)[1].split('=')[1].split()[0]); return dict(CLa=g('CLa'), x=g('Xnp')*1e3, Cnb=g('Cnb'), Clb=g('Clb'))
def body(d, CLa, deps):      # Munk: dCm/da = 2/(S c) * int (dw/da) A dx 를 단면적 기울기 대신 부피 식으로 (slender body M = 2 q a * int A (dup) dx). 날개 앞 1+upwash 는 1 로, 날개 자리 0, 뒤 (1-deps)*x/lt
    R = np.array(d['rings']); x, A, w = R[:, 0], R[:, 1]*1e-6, R[:, 2]*1e-3; xl, xt = d['xw'], d['xw']+d['cr']; lt = d['xq']-xt; S, c = d['in']['b']*7.5e-3*d['cr']/1e3, d['cr']/1e3
    up = lambda v: 1.15 if v < xl else 0. if v < xt else (1-deps)*(v-xt)/lt
    X = np.linspace(x[0], x[-1], 600); W2 = (2*np.interp(X, x, w))**2; k = np.array([up(v) for v in X]); return float(np.pi/2*np.trapezoid(W2*k, X/1e3)/(S*c))      # Multhopp (Gilruth): dCm/da = pi/(2 S c) int w^2 dbeta/da dx, 1/rad
def run(d, exe=None):
    full, wing = vlm(d), vlm(d, False); av = avl(d, exe) if exe else None; S, c = d['in']['b']*7.5e-3*d['cr']/1e3, d['cr']/1e3; AR = d['AR']; deps = 2*wing['CLa']/np.pi/AR
    cb = body(d, full['CLa'], deps); cg = (d['cg1']+d['cg2'])/2; kp = .3*np.pi*(d['pushD']/2e3)**2*(cg-d['trX'])/1e3/(S*c); f = lambda x: x+NOSE
    o = dict(vlm_np=f(full['x']), wing_np=f(wing['x']), CLa=full['CLa'], body_mm=-cb/full['CLa']*c*1e3, prop_mm=-kp/full['CLa']*c*1e3, Cnb=full['Cnb'], Clb=full['Clb']); o['np'] = o['vlm_np']+o['body_mm']+o['prop_mm']
    if av: o.update(avl_np=f(av['x']), avl_CLa=av['CLa'], avl_Cnb=av['Cnb'], avl_Clb=av['Clb']); o['np_avl'] = o['avl_np']+o['body_mm']+o['prop_mm']
    sv = d['vol'] if 'vol' in d else None; o['Cnb_body'] = -1.3*np.trapezoid(np.array(d['rings'])[:, 1]*1e-6, np.array(d['rings'])[:, 0]/1e3)/(S*d['in']['b']*7.5e-3)*d['H']/d['W']; o['strip_np'] = f(d['strip']); o['stripP_np'] = f(d['stripP']); return {k: round(float(v), 4) for k, v in o.items()}
if __name__ == '__main__':
    L = json.load(open(sys.argv[1], encoding='utf8')); exe = sys.argv[3] if len(sys.argv) > 3 else None; out = []
    for d in L: out.append(dict(d['in'], Vh=round(d['Vh'], 3), Vv=round(d['Vv'], 4), gap=round(d['gap'], 1), **run(d, exe))); print(json.dumps(out[-1]), flush=True)
    if len(sys.argv) > 2 and sys.argv[2] != '-': json.dump(out, open(sys.argv[2], 'w'), indent=1)
