"""[V 꼬리 이전 도구, 무게 표 부분 안 돎 (12-25 확인)] 날개폭별 성능 비교 (12-21). python tools/span_sweep.py [results_2m/span_sweep.json]
규칙 (sweep): 시위 204 mm, 날개 앞전·꼬리 자리 (tbX1 133.5) 는 2000 그대로. 꼬리는 Vh 0.499 · Vv 0.0334 가 되게 크기만 바꿈
 (수평: 폭 ∝ 날개폭, 폭 70 (베드 끝) 넘으면 시위를 키움 / 수직: 높이·시위 같은 비로). 페이지 (fuselage.html, page_try) 로 두 번 맞춤.
무게 = cg_2m.old()/new() 그대로 (2000 은 3mf 순무게). 다른 폭은 날개 조각 3~5·에일러론 = 2000 순무게 x 길이 비, 꼬리 = 2000 순무게 x 넓이 비 (추정).
중립점 = aero_np (AVL, 몸통·프롭 항). 무게추 = 붐 앞 끝 (x -150), 95 % 뒤쪽 무게중심이 뒤 한계보다 2.8 mm 앞 (지금 2000 고른 값과 같은 기준) 이 되는 가장 작은 10 g 단위.
고정익 순항 = 저항 쌓기 (날개 NeuralFoil SD7062 + 유도 e 0.8 + 몸통·붐·꼬리 마찰 + 멈춘 리프트 모터·다리 = 페이지 식) 추정. 리프트 모터는 끔."""
import sys, json, copy, pathlib, re, time, datetime, subprocess, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import cg_v3 as C, cg_2m as G, spar_2m as SP, page_try as PT, aero_np as AN
ROOT = C.ROOT; K = 7.5; RHO, NU = 1.225, 1.5e-5; CLMAX = (1.2, 1.5); VH, VV = 0.499, 0.0334
import os; AVL = os.environ.get('AVL_EXE') or str(pathlib.Path.home()/'Desktop/비행기/design/analysis/tools/avl352.exe')      # 다른 곳에 있으면 환경 변수 AVL_EXE
SPANS = sorted({1400, 1425, 1500, 1600, 1700, 1800, 1900, 2000, 2100, 2200})
CAP_WH = 5.2*0.8*22.2; ETA = (0.50, 0.55, 0.60)      # 배터리 80 % 씀, 전기→추력 효율 (프롭 0.7 x 모터 0.85 x ESC 0.95 ≈ 0.56, 추정)
PLATE = {'날개 3': (241.5, 7.40), '날개 4': (219.6, 7.17), '날개 5': (209.6, 5.65), '에일러론': (83.3, 3.35), '수평 꼬리': (119.1, 5.05), '수직 꼬리': (77.8, 3.68)}  # 2000 판 무게 g / 시간 h (SPAN_2000_REPORT 3절)
W2000 = json.loads((ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8'))['parts']

def tail0(span):
    r = span/2000.; hb, hc = (70*r, 15.) if r <= 1 else (70., 15*r); return dict(b=span/K, hsB=hb, hsC=hc, vfH=37.5*r, vfC=19*r, tbX1=133.5)
def fit_tail():
    """페이지로 Vh·Vv 맞춤 (2번)."""
    I = [tail0(s) for s in SPANS]; R = PT.tries(I)
    for k, (i, d) in enumerate(zip(I, R)):
        if abs(d['Vh']/VH-1) < .003 and abs(d['Vv']/VV-1) < .003: continue
        fh, fv = VH/d['Vh'], np.sqrt(VV/d['Vv'])
        if i['hsB']*fh <= 70: i['hsB'] *= fh
        else: i['hsC'] *= i['hsB']*fh/70; i['hsB'] = 70.
        i['vfH'] *= fv; i['vfC'] *= fv
    return I, PT.tries(I)
def weights(d, span):
    """2000 순무게에서 비례 (추정). 날개 조각 1·2 (y 0~369.3) 는 같음."""
    I = d['in']; half = span/2; o = (half-369.3)/(1000-369.3); W = {k: list(v) for k, v in W2000.items()}
    if abs(span-2000) < 1: return W, 0
    out = sum(W2000[f'날개 {i} ×2'][0] for i in (3, 4, 5)); xo = sum(W2000[f'날개 {i} ×2'][0]*W2000[f'날개 {i} ×2'][1] for i in (3, 4, 5))/out
    for i in (3, 4, 5): W.pop(f'날개 {i} ×2')
    W['날개 3~5 ×2 (길이 비례)'] = [out*o, xo]; al = (d['ail'][1]-d['ail'][0])/420.; W['에일러론 ×2'][0] *= al
    dTE = d['xTE']-990.; sh, sv = I['hsB']*I['hsC']/(70*15), I['vfH']*I['vfC']/(37.5*19)
    W['수평 꼬리 반쪽 ×2 (+엘리베이터)'] = [W2000['수평 꼬리 반쪽 ×2 (+엘리베이터)'][0]*sh, 996.0+dTE-.4*(I['hsC']-15)*K]
    W['수직 꼬리 + 러더'] = [W2000['수직 꼬리 + 러더'][0]*sv, 983.0+dTE-.4*(I['vfC']-19)*K]
    for n in ('꼬리 페어링 본체', '꼬리 페어링 앞 덮개', '꼬리 서보 덮개 E', '꼬리 서보 덮개 R'): W[n] = [W2000[n][0]*(1+.5*(max(I['hsC']/15, I['vfC']/19)-1)), W2000[n][1]+dTE]
    return W, out*o
def cg95(a, n=20000): return C.mc(a, n=n)[0][2]
def ballast(a0, d, W, cfg, NPx, margin=2.75):      # 2000 고른 값 (120 g -> 2.78 mm) 과 같은 기준
    aft = NPx-16.32
    for g in range(0, 801, 10):
        a = G.new(a0, d, W, dict(cfg, nose=g, noseX=-150, noseN='붐 앞 끝 무게추 ×2'))
        if aft-cg95(a) >= margin: return g, a
    return None, a
def polar_wing(foil):
    import aerosandbox as asb
    af = asb.Airfoil(name='sd', coordinates=np.array(foil)); al = np.arange(-4, 14.01, .25); T = {}
    for Re in (1.5e5, 2e5, 2.5e5, 3e5, 4e5, 5e5):
        r = af.get_aero_from_neuralfoil(alpha=al, Re=Re, model_size='xlarge'); cl, cd = np.array(r['CL']), np.array(r['CD']); i = int(np.argmax(cl)); T[Re] = (cl[:i+1], cd[:i+1])
    n10 = asb.Airfoil('naca0010'); cd0t = {Re: float(n10.get_aero_from_neuralfoil(alpha=0., Re=Re, model_size='xlarge')['CD'][0]) for Re in (1e5, 1.5e5, 2e5, 3e5, 4e5)}
    def cdw(cl, Re):
        ks = sorted(T); v = [float(np.interp(cl, *T[k])) for k in ks]; return float(np.interp(np.log(Re), np.log(ks), v))
    def cdt(Re): ks = sorted(cd0t); return float(np.interp(np.log(Re), np.log(ks), [cd0t[k] for k in ks]))
    return cdw, cdt
def cf(Re): return .455/np.log10(Re)**2.58
def cda_fixed(d, V):
    """날개·꼬리 뺀 저항 넓이 m² (속도 V 에서). 몸통 = rings 젖은 넓이 x 마찰 x 모양 (Raymer), 붐, 멈춘 리프트 모터+받침 (페이지 Cd 0.9 식, MOT 6.0x3.2 cm), 프롭 4 (추정), 다리 (페이지 메시지 값)."""
    R = np.array(d['rings']); x = R[:, 0]/1e3; a, b = R[:, 2]/1e3, (R[:, 4]-R[:, 3])/2e3; per = np.pi*(3*(a+b)-np.sqrt((3*a+b)*(a+3*b))); Sw = float(np.trapezoid(per, x)); L = x[-1]-x[0]
    f = L/max(2*np.sqrt(R[:, 1].max()/1e6/np.pi), 1e-3); fus = Sw*cf(V*L/NU)*(1+60/f**3+f/400)
    Lb = (d['boomX'][1]-d['boomX'][0])/1e3; boom = 2*np.pi*.025*Lb*cf(V*Lb/NU)*1.05
    mot = 4*(.060*.032*.9+.0001); prop = 4*.00025
    leg = next((float(re.search(r'약 ([\d.]+) N', t).group(1)) for c, t in d['msgs'] if '다리 순항 저항' in t), .97)/(.5*RHO*(80/3.6)**2)
    return dict(몸통=fus, 붐=boom, 리프트모터=mot, 멈춘프롭=prop, 다리=leg, 피토_틈_기타=.0005)
def cruise(d, span, m, cdw, cdt, k=1.0, e=.8):
    S = span*.204/1e3; AR = span/204.; Sh = d['in']['hsB']*d['in']['hsC']*K*K/1e6; Sv = d['in']['vfH']*d['in']['vfC']*K*K/1e6; Wn = m*9.80665
    def drag(V):
        q = .5*RHO*V*V; CL = Wn/(q*S); Re = V*.204/NU; cdp = cdw(CL, Re); ct = cdt(V*d['in']['hsC']*K/1e3/NU)
        fx = cda_fixed(d, V); cd0 = (sum(fx.values())*k+(Sh+Sv)*ct*1.1)/S
        return q*S*(cdp+cd0+CL*CL/(np.pi*e*AR)), CL, cdp, cd0
    Vs = np.sqrt(2*Wn/(RHO*S*CLMAX[0])); Vc = 1.3*Vs; Dc, CLc, cdp, cd0 = drag(Vc)
    Vg = np.linspace(Vs*1.15, 35, 200); Ds = np.array([drag(v)[0] for v in Vg]); Ps = Ds*Vg; ib = int(np.argmin(Ds)); ie = int(np.argmin(Ps))
    return dict(V순항kmh=Vc*3.6, CL순항=CLc, 저항N=Dc, LD순항=Wn/Dc, 날개단면cd=cdp, CD0나머지=cd0, 순항전력W=Dc*Vc/ETA[1], 순항분=CAP_WH/(Dc*Vc/ETA[1])*60,
                LD최대=Wn/Ds[ib], V최대LDkmh=Vg[ib]*3.6, 최소전력W=Ps[ie]/ETA[1], V최소전력kmh=Vg[ie]*3.6, 최장분=CAP_WH/(Ps[ie]/ETA[1])*60, cda=cda_fixed(d, Vc))
def main():
    t0 = time.time(); out = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT/'results_2m/span_sweep.json'
    import os, pickle; cache = os.environ.get('SWEEP_CACHE')
    if cache and pathlib.Path(cache).exists(): I, P, NP = pickle.load(open(cache, 'rb'))
    else: I, P, NP = *fit_tail(), None
    print('꼬리 맞춤', round(time.time()-t0), 's', flush=True)
    todo = P if NP is None else []; NP = NP or []
    for d in todo:
        if abs(d['in']['b']*K-2000) < 1: NP.append(dict(np_avl=306.0, src='np_chosen.json (AVL)')); continue      # 2000 = 이미 고른 값 그대로
        r = AN.run(d, AVL); NP.append(dict(np_avl=r['np_avl'], vlm=r['np'], strip=r['stripP_np'], Cnb_avl=r['avl_Cnb'], src='aero_np 다시 셈 (AVL)')); print(d['in']['b']*K, r['np_avl'], flush=True)
    if cache: pickle.dump((I, P, NP), open(cache, 'wb'))
    a0, _ = G.old(); import v3_params, make_v3 as M; RO = M.rods(v3_params.read()); ln = lambda k: next(v[3]-v[2] for n, v in RO.items() if n.startswith(k))
    cdw, cdt = polar_wing(P[0]['foil']); rows = []
    for span, i, d, npd in zip(SPANS, I, P, NP):
        half = span/2; W, outer = weights(d, span); Lout = ln('바깥')*(.85*(half-408.75))/(.85*(1000-408.75))
        cfg = dict(outer=(12, 10, Lout), inner=ln('안쪽'), rods=12, vsp=ln('수직')+(i['vfH']-37.5)*K)
        g, a = ballast(a0, d, W, cfg, npd['np_avl']); M_, x = C.tot(a); xs, ms = C.mc(a)
        h = C.hover(M_, x, -131., 664.); S = span*.204/1e3; kg = M_/1e3
        Vs = [np.sqrt(2*kg*9.80665/(RHO*S*c))*3.6 for c in CLMAX]
        wl = sum(v[0] for n, v in W.items() if n.startswith('날개'))/2/1e3/(half/1e3)
        s0 = SP.calc(half, kg, 0., yo=None, n=2.5); s1 = SP.calc(half, kg, wl, n=2.5); s38 = SP.calc(half, kg, 0., n=3.8)
        cr = cruise(d, span, kg, cdw, cdt); lo = cruise(d, span, kg, cdw, cdt, k=1.3, e=.75); hi = cruise(d, span, kg, cdw, cdt, k=.7, e=.85)
        pr = {k_: v for k_, v in PLATE.items()}; o = (half-369.3)/(1000-369.3); sh = i['hsB']*i['hsC']/(70*15); sv = i['vfH']*i['vfC']/(37.5*19); al = (d['ail'][1]-d['ail'][0])/420.
        fac = dict(날개3=o, 날개4=o, 날개5=o, 에일러론=al, 수평꼬리=sh, 수직꼬리=sv); pw = sum(v[0]*f for v, f in zip(PLATE.values(), fac.values())); pt = sum(v[1]*f for v, f in zip(PLATE.values(), fac.values()))
        rows.append(dict(span=span, b_cm=i['b'], tail=dict(hsB_mm=i['hsB']*K, hsC_mm=i['hsC']*K, vfH_mm=i['vfH']*K, vfC_mm=i['vfC']*K, Vh=d['Vh'], Vv=d['Vv'], 뒤프롭간격mm=d['gap'], 러더조각높이mm=i['vfH']*K-39.75),
            S_m2=S, AR=span/204., 무게kg=kg, 무게_5_95=[ms[0]/1e3, ms[2]/1e3], 날개하중=kg/S, 무게추g=g, CG=x, CG95=xs[2], 중립점=npd['np_avl'], 중립점src=npd['src'], 정적여유=(npd['np_avl']-x)/2.04, 정적여유95=(npd['np_avl']-xs[2])/2.04,
            실속kmh=Vs[0], 실속kmh_CL15=Vs[1], 순항kmh=1.3*Vs[0], 순항kmh_CL15=1.3*Vs[1], TW100=4*4644/M_, TW80=4*3276/M_, 호버A=h['전체A'], 호버분=h['분'], 모터앞뒤g=[h['앞모터g'], h['뒤모터g']], 가장힘든몫=h['가장힘든몫'],
            고정익=dict(가운데={k_: v for k_, v in cr.items() if k_ != 'cda'}, 나쁜쪽={k_: lo[k_] for k_ in ('LD순항', '순항분', '최장분', 'LD최대')}, 좋은쪽={k_: hi[k_] for k_ in ('LD순항', '순항분', '최장분', 'LD최대')}, cda_m2=cr['cda']),
            스파_2p5g_안덜음=dict(안쪽=s0['안쪽관MPa'], 바깥=s0['바깥관MPa'], 봉=s0['Al봉MPa'], 처짐mm=s0['끝처짐mm']), 스파_2p5g_덜어줌=dict(안쪽=s1['안쪽관MPa'], 바깥=s1['바깥관MPa'], 봉=s1['Al봉MPa'], wlin=wl), 스파_3p8g_안덜음=dict(안쪽=s38['안쪽관MPa'], 바깥=s38['바깥관MPa'], 봉=s38['Al봉MPa']),
            보관_날개팔mm=1002+(half-1000), 보관_날개만mm=959+(half-1000), 보관_몸통꼬리mm=1054+(d['xTE']-990), 보관_몸통꼬리폭mm=i['hsB']*K, 바깥스파mm=Lout, 날개바깥조각수=int(np.ceil((half-369.3)/220)),
            출력_폭따라_g=pw, 출력_폭따라_h=pt, msgs_bad=[t[:160] for c, t in d['msgs'] if 'bad' in c]))
        print(span, round(kg, 3), 'g', g, round(x, 1), 'SM', round(rows[-1]['정적여유'], 1), 'Vs', round(Vs[0], 1), 'hov', h['분'], 'LD', round(cr['LD순항'], 2), round(cr['순항분'], 1), flush=True)
    # 검산: 예전 1425 (그 기체 그대로) 와 2000 (지금)
    o1 = G.report('예전 1425 검산', copy.deepcopy(a0), 293.3); m1 = o1['무게g']/1e3; S1 = 1.425*.204
    old = dict(무게kg=m1, CG=o1['CG'], 정적여유=o1['정적여유pct'], 실속kmh=np.sqrt(2*m1*9.80665/(RHO*S1*1.2))*3.6, TW100=o1['TW100'], TW80=o1['TW80'], 호버A=o1['호버']['전체A'], 호버분=o1['호버']['분'], 날개하중=m1/S1,
               스파_6p4kg_덜어줌_wlin=SP.calc(712.5, 6.4, (240.9+228.1+123.4+120.5+122.7+45)/2/712.5, n=2.5), 꼬리='54×14 / 28×15 / 123.5 (설계 cm), Vh 0.454 Vv 0.036')
    old['순항kmh'] = 1.3*old['실속kmh']
    ref = {1425: dict(무게kg=5.94, 실속kmh=59, 순항kmh=77, 호버분=7.4, TW100=3.13, 날개하중=20.4), 2000: dict(무게kg=6.55, 실속kmh=53, 순항kmh=69, TW100=2.84, 호버A=38.8, 호버분=6.4, 정적여유=11.7, Vh=.499, Vv=.0334)}
    r2 = next(r for r in rows if r['span'] == 2000); chk = dict(예전1425_그기체=dict(계산=old, 알려진값=ref[1425]), 지금2000=dict(계산={k_: r2[k_] for k_ in ('무게kg', '실속kmh', '순항kmh', 'TW100', '호버A', '호버분', '정적여유', '무게추g', 'CG')} | dict(Vh=r2['tail']['Vh'], Vv=r2['tail']['Vv']), 알려진값=ref[2000]),
        규칙1425=dict(설명='sweep 규칙 (꼬리 자리 2000 그대로, Vh 0.499 Vv 0.0334, 몸통 3·4 벽 2줄, 대칭 코) 으로 1425 를 다시 만든 값. 예전 기체와 다름', **{k_: next(r for r in rows if r['span'] == 1425)[k_] for k_ in ('무게kg', '실속kmh', '호버분', 'TW100', '정적여유', '무게추g')}))
    res = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), tool='tools/span_sweep.py', git=subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip(),
               inputs=dict(시위mm=204, CLmax=CLMAX, 순항='1.3 x 실속', 공기=dict(rho=RHO, nu=NU), 배터리='6S 5200 mAh x 80 %, 755 g (추정)', 리프트='MN501-S KV360 x4, P18x6.1, 24 V 표 (cg_v3.T18), 스로틀 상한 80 %', 앞모터='AT3520 + APC 10x7E',
                           꼬리규칙='꼬리 자리 tbX1 133.5 (2000 그대로), Vh 0.499, Vv 0.0334', 무게='2000 = 3mf 순무게 (weights_2m.json); 다른 폭 = 날개 3~5·에일러론 길이 비, 꼬리 넓이 비 (추정)', 중립점='AVL 3.52 + 몸통·프롭 항 (aero_np), 2000 = 306.0',
                           무게추='붐 앞 끝 (x -150), 95 % 뒤 무게중심이 뒤 한계 (중립점 - 8 %) 보다 2.8 mm 앞', 고정익='NeuralFoil SD7062 + e 0.8 + 몸통·붐·꼬리 마찰 + 멈춘 리프트 모터 (Cd 0.9) + 다리 (페이지 0.97 N @80) + 기타 5 cm², 효율 0.55; 띠 = 나머지 저항 x0.7~1.3, e 0.85~0.75 (모두 추정)',
                           스파='spar_2m.calc, 실제 무게, 반폭, 바깥 관 끝 y = 0.85 규칙', 보관='2000 실측 (1002 / 959 / 1054) + 반폭 차이', 출력='2000 판 무게·시간 x 길이·넓이 비 (날개 3~5, 에일러론, 수평·수직 꼬리), 추정'),
               검산=chk, rows=rows, sec=round(time.time()-t0))
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding='utf8'); print('저장', out, res['sec'], 's')
if __name__ == '__main__': main()
