"""JSBSim 과 교차 비교. 같은 무게·관성·공력 표 (JSBSim XML 을 여기서 만듦) 로 (1) 공중 회전 (2) 활공 (피치 흔들림 + 옆미끄럼 4도). python verify_jsb.py -> results/verify_jsb.json
JSBSim 은 따로 만든 운동식·적분기·표 읽기를 씀. 땅: JSBSim 은 자전하는 지구라 극 (원심력 0) 에서 풂. 첫 실행은 적도라 중력이 0.034 m/s2 작게 나왔고 (원심력), 적분기가 1차라 회전이 0.87 도/s 어긋났음, 중력 크기는 JSBSim 값을 우리 쪽에도 넣어 맞춤."""
import pin, json, datetime, tempfile, pathlib, shutil, numpy as np, jsbsim
import plant as B; from plant import *
FT, LB, SL, AK = 3.280839895, 0.2248089431, 0.0685217659, .737562149
A = load_aero(); P = build(aero=A, cg_y=0.); P = P._replace(I=np.diag(np.diag(P.I)), Iinv=np.diag(1/np.diag(P.I)), qd=np.zeros(3), fp=np.concatenate([P.fp[:8], [0.]]))
def table(a, name):      # 받음각 x 옆미끄럼 (라디안)
    r = ['    '+' '.join(f'{np.radians(b):.8f}' for b in A['be'])]+[f'    {np.radians(x):.8f} '+' '.join(f'{v:.8f}' for v in row) for x, row in zip(A['al'], a)]; return '<table name="%s"><independentVar lookup="row">aero/alpha-rad</independentVar><independentVar lookup="column">aero/beta-rad</independentVar><tableData>\n%s\n</tableData></table>' % (name, '\n'.join(r))
def tab1(v): return '<table><independentVar>aero/alpha-rad</independentVar><tableData>\n'+'\n'.join(f'{np.radians(x):.8f} {q:.8f}' for x, q in zip(A['al'], v))+'\n</tableData></table>'
def xml(d, aero=True, el=0.):
    ax = '<aerodynamics><axis name="X"><function name="aero/z"><product><value>0</value><value>1</value></product></function></axis><axis name="Y"/><axis name="Z"/></aerodynamics>'; j, f = [(i, t) for i, t in [B.loc(A['de'], el)]][0]; D = A['damp']; ps = A['psx']
    if aero:
        bb = lambda n: f'<property>{n}</property>'
        def fn(name, k, L, dm, extra=()):
            e = A['ele'][k]; c1 = (1-f)*e[:, j]+f*e[:, j+1]; t = [f'<table_ph/>'] ; s = f'<function name="{name}"><product><property>aero/qbar-psf</property><property>metrics/Sw-sqft</property>{L}<sum>'+table(A['st'][k], 't'+str(k)); s += '<product>'+tab1(c1)+'<sum><value>1</value><product><value>-1</value><pow><sin><property>aero/beta-rad</property></sin><value>2</value></pow></product></sum></product>'
            if dm is not None: s += tab1(ps[dm])
            for p, o, ref in extra: s += f'<product>{tab1(D[p])}<property>velocities/{o}-rad_sec</property><property>{ref}</property></product>'
            return s+'</sum></product></function>'
        bi, ci = 'aero/bi2vel', 'aero/ci2vel'; b_, c_ = '<property>metrics/bw-ft</property>', '<property>metrics/cbarw-ft</property>'
        ax = '<aerodynamics>'+''.join(f'<axis name="{n}">{fn("aero/F"+n, *q)}</axis>' for n, q in dict(X=(0, '', 0, [(0, 'q-aero', ci)]), Y=(1, '', None, [(3, 'p-aero', bi), (6, 'r-aero', bi)]), Z=(2, '', 1, [(1, 'q-aero', ci)]), ROLL=(3, b_, None, [(4, 'p-aero', bi), (7, 'r-aero', bi)]), PITCH=(4, c_, 2, [(2, 'q-aero', ci)]), YAW=(5, b_, None, [(5, 'p-aero', bi), (8, 'r-aero', bi)])).items())+'</aerodynamics>'
    I = np.diag(P.I); z = lambda n: f'<location name="{n}" unit="M"><x>0</x><y>0</y><z>0</z></location>'
    (d/'aircraft/qp').mkdir(parents=True, exist_ok=True); (d/'aircraft/qp/qp.xml').write_text(f'''<?xml version="1.0"?><fdm_config name="qp" version="2.0" release="BETA"><fileheader><author>x</author></fileheader>
<metrics><wingarea unit="M2">{P.Sref}</wingarea><wingspan unit="M">{P.bref}</wingspan><chord unit="M">{P.cref}</chord><htailarea unit="M2">0</htailarea><htailarm unit="M">0</htailarm><vtailarea unit="M2">0</vtailarea><vtailarm unit="M">0</vtailarm>{z("AERORP")}{z("EYEPOINT")}{z("VRP")}</metrics>
<mass_balance><ixx unit="KG*M2">{I[0]}</ixx><iyy unit="KG*M2">{I[1]}</iyy><izz unit="KG*M2">{I[2]}</izz><ixy unit="KG*M2">0</ixy><ixz unit="KG*M2">0</ixz><iyz unit="KG*M2">0</iyz><emptywt unit="KG">{P.m}</emptywt>{z("CG")}</mass_balance>
<ground_reactions/><propulsion/><flight_control name="x"/>{ax}</fdm_config>'''.replace('aero/alpha-rad</independentVar><independentVar lookup="column"', 'aero/alpha-rad</independentVar><independentVar lookup="column"'), encoding='utf8')
def run(y, T, aero, el, dt=.001):
    d = pathlib.Path(tempfile.mkdtemp()); xml(d, aero, el); f = jsbsim.FGFDMExec(str(d), None); f.set_debug_level(0); assert f.load_model('qp', True); f.set_dt(dt); R0 = rotm(y[6:10]); vb = R0.T@y[3:6]
    f['simulation/gravity-model'] = 0
    for k in ('rate/rotational', 'rate/translational', 'position/rotational', 'position/translational'): f['simulation/integrator/'+k] = 4      # Adams-Bashforth 3차 (기본은 1차 네모 적분)
    e = np.degrees([np.arctan2(R0[2, 1], R0[2, 2]), -np.arcsin(R0[2, 0]), np.arctan2(R0[1, 0], R0[0, 0])]); f['ic/lat-geod-deg'] = 89.99; f['ic/h-sl-ft'] = -y[2]*FT; f['ic/phi-deg'], f['ic/theta-deg'], f['ic/psi-true-deg'] = e; f['ic/u-fps'], f['ic/v-fps'], f['ic/w-fps'] = vb*FT; f['ic/p-rad_sec'], f['ic/q-rad_sec'], f['ic/r-rad_sec'] = y[10:13]
    assert f.run_ic(); return f, d
def cmp_(y, T, aero, el):
    f, d = run(y, T, aero, el); g0 = f['accelerations/gravity-ft_sec2']/FT; rho = f['atmosphere/rho-slugs_ft3']*515.378818 if aero else 0.; n = int(T/.001)
    Pk = P._replace(rho=rho if aero else 1e-12); X = np.zeros(2); h0 = f['position/h-sl-ft']; tr = []; q = y.copy(); Z = np.zeros; sv = np.array([0, el, el]); FN = Z(4); c = Z(4); er = []
    for i in range(n):
        Pk = Pk._replace(rho=f['atmosphere/rho-slugs_ft3']*515.378818 if aero else 1e-12); f.run(); q = step(Pk, q, .001, Z(4), 0., sv, Z(3), 23., Z(5), np.concatenate([rotm(q[6:10]).T@np.array([0, 0, (f['accelerations/gravity-ft_sec2']/FT-9.80665)*P.m]), Z(3)]), FN, c)
        if (i+1) % 1000 == 0: R_ = rotm(q[6:10]); vb = R_.T@q[3:6]; er.append([np.linalg.norm(vb), np.linalg.norm([f[f'velocities/{k}-fps'] for k in 'uvw'])/FT, -q[2], f['position/h-sl-ft']/FT, np.degrees(-np.arcsin(R_[2, 0])), f['attitude/theta-deg'], np.degrees(np.arctan2(R_[2, 1], R_[2, 2])), f['attitude/phi-deg'], *np.degrees(q[10:13]), *np.degrees([f[f'velocities/{k}-rad_sec'] for k in 'pqr'])])
    shutil.rmtree(d, ignore_errors=True); return np.array(er), rho
if __name__ == '__main__':
    e1, _ = cmp_(y0(pos=(0, 0, -500), om=(2., 3., 1.5)), 5., False, 0.); y = y0(pos=(0, 0, -300), vel=(19, 1.3, 1.5), eul=(4, 5, 0), om=(.1, .1, 0)); y[18:21] = [0, -2, -2]; e2, rho = cmp_(y, 10., True, -2.); np.set_printoptions(precision=3, suppress=True, linewidth=200); print(e1); print(e2)
    d1 = np.abs(e1[:, 8:11]-e1[:, 11:14]).max(); Lz = abs(e2[-1, 2]-300); dv, dh, dth, dph = np.abs(e2[:, 0]/e2[:, 1]-1).max(), np.abs(e2[:, 2]-e2[:, 3]).max(), np.abs(e2[:, 4]-e2[:, 5]).max(), np.abs(e2[:, 6]-e2[:, 7]).max(); L = 19*10
    R = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), jsbsim=jsbsim.__version__, aero=A['sha'], 회전_각속도최대차_deg_s=float(d1), 활공_속도차_비=float(dv), 활공_높이차_m=float(dh), 활공_간거리_m=L, 피치차_deg=float(dth), 롤차_deg=float(dph), 합격=bool(d1 < .5 and dv < .01 and dh/L < .01)); print(R); (H/'results/verify_jsb.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
