"""날개폭 2000 무게·무게중심. 먼저 예전 (1425, 12-20) 5.94 kg / 273.3 을 다시 만들어 보고 (검산), 거기서 날개·꼬리·스파만 바꿈.
python tools/cg_2m.py [붐 앞 끝 무게추 합 g].  x = 진짜 코끝 0, 뒤로 + (페이지 x + 63.75)."""
import sys, re, json, pathlib, copy, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import cg_v3 as C
N = -C.NOSE
def old():
    """예전 12-20 부품표를 낱개로. cg_v3 ①~⑤ + 12-19 여유안 + inside_v3 의 12-20 더하기."""
    a = C.table()
    for pat, x in (('^배터리', 135), ('^폰', 288), ('^(STM32|분배판|BEC|수신기)', 170), ('^GPS', 300), (r'리프트 ESC.*\(뒤', 350)):
        for q in C.find(a, pat): q['x'] = x
    a.append(dict(n='전선: 뒤 ESC 를 앞으로 옮긴 모터선 연장', m=10, x=475, src='추정'))
    D = {'날개 2 ×2': (34.1, -.3), '날개 3 ×2': (-28.2, 1.), '날개 1 ×2': (-.1, 0), '날개 5 ×2': (.2, 0), '에일러론 안 ×2': (-2.4, 0), '에일러론 밖 ×2': (-2.4, 0)}
    xf, xr = -194.775+C.NOSE, 600.225+C.NOSE; a = C.newparts(a, {k: dict(dg=v[0], dx=v[1]) for k, v in D.items()}, xf, xr, 350); t19 = C.tot(a)
    import fold as FO, make_v3 as M; p = lambda x: x-N
    for pat, x in (('^(STM32|분배판|BEC|수신기)', p(75.0)), ('^배터리', p(M.BAT['x0']+M.BAT['pack']/2)), ('^폰', p(M.BAT['x0']+M.BAT['pack']+3+73.5)), ('^GPS', 476), (r'리프트 ESC.*\(앞', p(M.HUB['esc'][0])), (r'리프트 ESC.*\(뒤', p(M.HUB['esc'][1]))):      # 전장 = 12-20 자리 (ELEC x0 25 + 50). 12-21 에 옮긴 자리는 new() 에서
        for q in C.find(a, pat): q['x'] = x
    a = [q for q in a if '이음 블록' not in q['n']]; add = lambda n, m, x, s='추정': a.append(dict(n=n, m=m, x=x, src=s))
    add('출력 붐 허브 ×2', 2*156.9, p(222), '3mf 순무게'); add('출력 붐관 고리 ×4', 4*5.4, p(223), '3mf 순무게')
    for q in C.find(a, '^붐 카본관'): q.update(m=q['m']-7.4-4*FO.J['mid']*np.pi/4*(25**2-23**2)*1.55e-3, n='붐 카본관 Ø25/23 (나눈 뒤)')
    for x in FO.XH: add('접이 관절 ×2', 2*FO.J['g'], p(x), '판매 글 82 g'); add('접이 관절 2차 멈춤 끈 ×2', 2*FO.STRAP['g'], p(x+FO.sgn(FO.XH.index(x))*27.8), '추정 (벨크로 20 × 200)')
    add('피토·대기속도 센서·튜브·선 + 꽂이·덮개', 39, p(150)); add('모터선 연장 앞', 39.4, p(80)); add('모터선 연장 뒤', 34.6, p(345)); add('뿌리 커넥터 JX-9 2쌍 - 예전 XT60·6핀', 6, p(221)); add('커넥터 꽂이 ×4', 9.4, p(221), '3mf 순무게')
    add('출력 날개 1~4 12-20 다시 슬라이스로 늘어난 몫', 45, 264, '3mf 순무게')
    return a, t19
def rep(a, pat, **k): C.find(a, pat)[0].update(k)
def tube(D, d, L): return np.pi/4*(D*D-d*d)*L/1000*1.55
def new(a, d, W, cfg):
    """d = page_try 값 (꼬리 자리), W = 부품 무게·x (없으면 넓이로 어림), cfg = 스파·무게추."""
    a = copy.deepcopy(a); I = d['in']; dTE = d['xTE']-915.
    a = [q for q in a if not any(q['n'].startswith('출력 '+k) for k in ('날개 1', '날개 1~4', '날개 2', '날개 3', '날개 4', '날개 5', '에일러론', '수평 꼬리', '수직 꼬리', '몸통 3', '몸통 4 ', '꼬리 페어링', '꼬리 서보 덮개'))]
    for n, (m, x) in W.items(): a.append(dict(n='출력 '+n, m=m, x=x, src='3mf 순무게' if not cfg.get('guess') else '어림 (넓이 비례)'))
    a = [q for q in a if not q['n'].startswith(('날개 바깥 스파', '꼬리관 Ø22', '수평 꼬리 스파', '수직 꼬리 스파', 'V 판'))]; o = cfg['outer']
    a.append(dict(n=f"날개 바깥 스파 Ø{o[0]}/{o[1]} × {o[2]:.0f} mm ×2", m=2*tube(*o), x=246.3, src='계산')); rep(a, '^꺾임 이음', n=f'꺾임 이음 알루미늄 봉 Ø{o[1]} 7075 × 200 mm ×2', m=2*np.pi/4*o[1]**2*200*2.7e-3); rep(a, '^출력 스파 부싱', m=W_BUSH(a)); rep(a, '^날개 안쪽 스파', n=f"날개 안쪽 스파 Ø20/18 × {cfg['inner']:.0f} mm", m=tube(20, 18, cfg['inner']))
    import vtail as VTL; V = VTL.VT; xT = V['x1T']      # 12-23 V 꼬리: 꼬리관은 블록 안 x1T 까지, 수평·수직 스파 없음
    L = xT-d['x0B']; a.append(dict(n=f'꼬리관 Ø22/20 × {L:.0f} mm', m=tube(22, 20, L), x=(xT+d['x0B'])/2-N, src='계산'))
    hx = lambda k: float(np.mean([np.mean([VTL.at(s, *q)[0] for q in v[:2]]) for s in (1, -1) for n, v in VTL.rods_local(s).items() if n.startswith(k)]))-N
    c0, c1, c2 = V['cut']; a.append(dict(n=f'V 판 카본관 Ø10/8 × {c0:.0f} mm ×2', m=2*tube(10, 8, c0), x=hx('V 판 카본관'), src='계산'))
    a.append(dict(n=f'V 판 맞춤 봉 Ø4 × {c1:.0f} mm ×2', m=2*tube(4, 0, c1), x=hx('V 판 맞춤'), src='계산'))
    a.append(dict(n='V 판 접시머리 M3×12 ×2 + 인서트 M3×5.7 ×2', m=2*(1.0+0.5), x=VTL.XL+V['scr'][0]-N, src='추정'))
    a.append(dict(n='V 꼬리 서보 플러그 하우징 2쌍 (JR)', m=2*1.5, x=VTL.XL+V['conX']*V['c']-N, src='추정'))
    rep(a, '^힌지 봉', n=f'힌지 봉 Ø3 × {c2:.0f} mm ×2 + 서보 팔·막대·M2 나사 10', m=2*tube(3, 0, c2)+4+2, x=VTL.XH-N, src='계산 + 팔·막대·나사 6 g 추정')
    sw = V['srv']; rep(a, '^꼬리 서보 KST', x=VTL.XL+V['srvP'][1]*V['c']+sw[2]/2-N); rep(a, '^꼬리 서보 선', n='꼬리 서보 선 연장 (꼬리관 속 + 블록)', m=8+(xT-915+d['xTE']-915)*.02, x=(d['x0B']+xT)/2+20-N)
    rep(a, '^에일러론 서보', m=40+2*133*.012+4+2, x=322., n='에일러론 서보 ×2 + 팔·막대·경첩 8·M2 나사 10·선 (선 길어짐)', src='추정'); rep(a, '^조각 맞춤 봉', m=4.1*cfg.get('rods', 18)/12, n=f"조각 맞춤 봉 Ø3×30 ×{cfg.get('rods', 18)}"); rep(a, '^에폭시', m=32)
    for pat, x in cfg.get('move', {}).items():
        for q in C.find(a, pat): q['x'] = x
    if cfg.get('nose'): a.append(dict(n=cfg.get('noseN', '코 무게추'), m=cfg['nose'], x=cfg.get('noseX', 60), src='계산'))
    nd = C.ROOT/'results_2m/nose_delta_1221.json'      # 12-21 추력선 내림 (대칭 코): 바뀐 출력물의 전/후 순무게·x 차이 (tools/nose_delta.py)
    if nd.exists():
        for k, v in json.loads(nd.read_text(encoding='utf8')).items():
            for q in C.find(a, '^'+re.escape(k)): q['m'] = round(q['m']+v['dg'], 1); q['x'] = round(q['x']+v['dx'], 1)
        import make_v3 as M      # 12-21: 전장 상자를 코 천장 피해 뒤로 (make_v3.ELEC)
        for q in C.find(a, '^(STM32|분배판|BEC|수신기)'): q['x'] = M.ELEC['x0']+M.ELEC['L']/2-N
    ld = C.ROOT/'results_2m/lid_delta_1223.json'      # 12-23 배터리 윗뚜껑: 몸통 1·2·고리 1-2 차이 + 새 부품 (tools/lid_delta.py). 전장은 위에서 새 make_v3.ELEC 자리 (오른쪽 옆벽)
    if ld.exists():
        J = json.loads(ld.read_text(encoding='utf8'))
        for k, v in J['바뀐것'].items():
            for q in C.find(a, '^'+re.escape(k)): q['m'] = round(q['m']+v['dg'], 1); q['x'] = round(q['x']+v['dx'], 1)
        for k, v in J['새것'].items(): a.append(dict(n=k, m=v['g'], x=v['x'], src='3mf 순무게' if k.startswith('출력') else '계산'))
        a.append(dict(n='배터리 벨크로 끈 20 mm ×2 + 당김 고리 + 바닥 폼 3 mm', m=12.0, x=M.BAT['x0']+M.BAT['pack']/2-N, src='추정'))
    j2 = C.ROOT/'results_2m/joint_delta_1224.json'      # 12-24 이음 1-2 보강 (고리 28 mm, 벽 띠) + 배터리 뒤 멈춤 (tools/lid_delta.py --1224)
    if j2.exists():
        J = json.loads(j2.read_text(encoding='utf8'))
        for k, v in J['바뀐것'].items():
            for q in C.find(a, '^'+re.escape(k)): q['m'] = round(q['m']+v['dg'], 1); q['x'] = round(q['x']+v['dx'], 1)
        for k, v in J['새것'].items(): a.append(dict(n=k, m=v['g'], x=v['x'], src='3mf 순무게'))
    j3 = C.ROOT/'results_2m/hatch_delta_1224.json'      # 12-24 구조 해석 고침: 뒤 뚜껑 나사 10개 + 벽 3줄 + 안쪽 스파 속 보강관
    if j3.exists():
        J = json.loads(j3.read_text(encoding='utf8'))
        for k, v in J['바뀐것'].items():
            for q in C.find(a, '^'+re.escape(k)): q['m'] = round(q['m']+v['dg'], 1); q['x'] = round(q['x']+v['dx'], 1)
        for k, v in J['새것'].items(): a.append(dict(n=k, m=v['g'], x=v['x'], src=v['src']))
    import avionics as AV; RW = json.loads((C.ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8'))['raw']      # 12-25 기성 비행 제어기: 옛 전장 4줄 (STM32 등 95 g) 대신
    a = [q for q in a if not re.match('^(STM32|분배판|BEC|수신기|폰 받침)', q['n'])]+[dict(n=n, m=round(g, 1), x=x-N, src=s) for n, g, x, s in AV.items(RW)]; rep(a, '^GPS', n='GPS + 나침반 (Holybro Micro M9N)', m=16.0, src='제조사 16 g'); rep(a, r'^전선: 배터리 → 분배판', n='전선: 배터리 AS150U (불꽃 막이) · 10 AWG (뚜껑 밖으로)', m=71.0, x=80-N, src='커넥터 한 쌍 41.4 g (판매처) + 선 약 30 g 추정 (앞 구멍으로 돌아 약 0.3 m 길어짐, 70 g/m)')
    a += [dict(n='출력 '+n, m=round(sum(v for k, v in RW.items() if k.startswith(i)), 1), x=x-N, src='3mf 순무게') for n, i, x in (('꼬리관 덮개', '50_', 745.), ('꼬리 끝 마무리', '51_', 953.)) if cfg.get('cover', False)]      # 12-25: 꼬리 덮개는 선택 (첫 비행은 뺌). 기본 = 없음
    SC = M.SPAR_CORE; a.append(dict(n=f"날개 안쪽 스파 속 심관 Ø14/{SC['d']:.0f} × {SC['L']:.0f} mm", m=round(np.pi/4*(SC['D']**2-SC['d']**2)*SC['L']*1.55e-3, 1), x=246., src='계산 (1.55 g/cm3)')); a.append(dict(n='날개 안쪽 스파 속 심관 접착 (에폭시)', m=2.0, x=246., src='추정'))      # 12-25
    if cfg.get('strip', True): a.append(dict(n='날개 이음 PLA 띠 (1-2, 2-3 이음, 윗면·아랫면) + 에폭시', m=30.0, x=260.-N, src='추정 (날개 담당 계산 27~30 g, STL 전. 자리도 어림)'))      # 12-25 밤
    import nose_mount as NM      # 12-24 앞 모터 실물 길이 43 mm (예전 32 가정) + 어댑터·코 고리
    rep(a, '^출력 코 모터 받침 플러그', m=NM.PLUG_G); rep(a, '^앞 모터', x=NM.XMOT-N, src='제조사 표 218 g, 자리 = 통 가운데'); rep(a, '^앞 프롭', x=NM.XPROP-N); rep(a, '^스피너', x=NM.XSPIN-N)
    for n, (m, x, s) in NM.MASS.items(): a.append(dict(n=n, m=m, x=x-N, src=s))
    import legs2 as L2      # 12-24 다리 아치 (레일 없앰), 타공판 채움 50 %
    a = [q for q in a if not q['n'].startswith('출력 다리 레일')]; rep(a, '^출력 타공판', n='출력 타공판 (벽 4·50 %)', m=L2.GR['06']); a = [q for q in a if not re.match('^출력 다리 (앞|뒤)', q['n'])]+[dict(n=n, m=round(g, 1), x=x-N, src='3mf 순무게 + 추정 (legs2.items)') for n, g, x, _ in L2.items()]      # 12-24 밤 카본 ⊓ 틀 + 서스펜션
    RW = json.loads((C.ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8'))['raw']      # 12-25 몸통 2·3 은 마지막 3mf 순무게를 바로 읽음
    for k, m, x in (('출력 몸통 1 ', 67.5, 75.9), ('출력 몸통 2', RW['01_몸통조각_2of4_가운데_세움_x0.75'], 262.6), ('출력 몸통 3', RW['01_몸통조각_3of4_뒤_세움_x0.75'], 451.5), ('출력 몸통 이음고리 1-2', 12.5, 140.8), ('출력 붐 허브', 324.1, None), ('출력 뒤 뚜껑', 45.4, None), ('출력 배터리 끈 다리', 13.6, None), ('출력 배터리 윗뚜껑', RW['29_배터리뚜껑_PLA'], None), ('출력 배터리 뒤 멈춤', RW['31_배터리뒤멈춤_받침_PLA']+RW['31_배터리뒤멈춤_꽂는판_PLA'], None)): rep(a, '^'+re.escape(k), m=m, **({} if x is None else dict(x=x)))      # 12-24 밤: 마지막 3mf 순무게와 새 조각 자리 (겉면 무게중심, 코끝 0) 를 바로. 이음 2-3 맞춤 봉 1.2 g 은 몸통 2·3 에 나눠 넣음
    T = dict(M.TRIM, **cfg.get('bat', {})); T['x'] = cfg.get('batx', M.TRIM['x']); rep(a, '^배터리 6S', n=f"배터리 6S {T['Ah']*1000:.0f} ({T['L']:.0f}×{T['W']:.0f}×{T['H']:.0f})", m=T['g'], x=T['x']+T['L']/2-N, src=f"판매처 값 {T['g']:.0f} g"+' (자리 ±20 mm 흔듦은 예전 자와 같게 = 추정)'); rep(a, '^배터리 벨크로', x=T['x']+T['L']/2-N)      # 12-24 앞뒤 조절
    rep(a, '^앞 ESC', x=M.FESC['x0']+M.FESC['L']/2-N, n='앞 ESC 6S 40~50 A (왼쪽 옆벽)'); C.hover.__defaults__ = (22.2, 24.0, T['Ah']*0.8, 0.95)
    return a
def W_BUSH(a):      # 부싱 순무게: 다시 슬라이스한 값 (weights_2m raw)
    return json.loads((C.ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8'))['raw']['21_스파부싱_PETG_같은것2개_x0.75']*2      # raw = 한 개 값
def guess(d):
    """슬라이스 전 어림: 예전 3mf 순무게 x 넓이·길이 비. 날개 g/mm = 예전 조각 4·5 (61 g / 125.6 mm)."""
    I = d['in']; half = I['b']*7.5/2; dTE = d['xTE']-915.; sh, sv = I['hsB']*I['hsC']/756, I['vfH']*I['vfC']/420
    return {'날개 1 ×2': (229.4, 299), '날개 2 ×2': (259.8, 296.7), '날개 3 ×2': (124.5, 291), '날개 바깥 ×2': (2*.486*(half-461.25), 286), '에일러론 ×2': (54.4*(half*.42)/299, 384.5),
            '수평 꼬리 ×2': (82.4*sh, 924+dTE-.4*(I['hsC']-14)*7.5), '수직 꼬리 + 러더': (40.2*sv, 925+dTE-.4*(I['vfC']-15)*7.5), '꼬리 페어링·덮개': (34.1*(1+.5*(max(I['hsC']/14, I['vfC']/15)-1)), 893+dTE-.5*(I['vfC']-15)*7.5)}
def report(name, a, np_, xf=-131., xr=664.):
    C.NP = np_; C.AFT = np_-16.32; d = C.report(name, a, xf, xr); d['뒤한계'] = round(C.AFT, 1); d['한계까지'] = round(C.AFT-d['CG'], 1); d['95%뒤에서_정적여유'] = round((np_-d['CG_5_50_95'][2])/204*100, 1); return d
if __name__ == '__main__':
    d = json.loads((C.ROOT/'results_2m/page_2m.json').read_text(encoding='utf8'))[0]; W = json.loads((C.ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8'))['parts']; PICK = int(sys.argv[1]) if len(sys.argv) > 1 else 150; NPA = 309.2      # 12-23 V 꼬리: 중립점 = AVL (vtail_np.json np_나쁜쪽 309.24, VLM 313.09). 예전 ㅗ 306.0
    a, t = old(); print('12-19 다시 셈', np.round(t, 1), '(5180 / 268.1)'); print('12-20 다시 셈', np.round(C.tot(a), 1), '(5940 / 273.3)')
    import v3_params, make_v3 as M; RO = M.rods(v3_params.read()); ln = lambda k: next(v[3]-v[2] for n, v in RO.items() if n.startswith(k))
    base = dict(outer=(14, 12, ln('바깥')), inner=ln('안쪽'), rods=12); R = dict(old=report('예전 1425', a, 293.3))
    for g in (0, 40, 80, 100, 120, 135, 140, 150, 160, 200, 240): R[f'붐앞끝_{g}g'] = report(f'2000, 붐 앞 끝 무게추 {g} g', new(a, d, W, dict(base, nose=g, noseX=-150, noseN='붐 앞 끝 무게추 ×2')), NPA)
    for g in (60, 120): R[f'코_{g}g'] = report(f'2000, 코 무게추 {g} g', new(a, d, W, dict(base, nose=g)), NPA)
    R['chosen'] = dict(R[f'붐앞끝_{PICK}g'], 무게추g=PICK, 무게추x=-150); R['items'] = new(a, d, W, dict(base, nose=PICK, noseX=-150, noseN='붐 앞 끝 무게추 ×2'))
    R['꼬리덮개_있음_150g'] = dict(report('꼬리 덮개 있음, 무게추 150 g', new(a, d, W, dict(base, nose=150, noseX=-150, noseN='붐 앞 끝 무게추 ×2', cover=True)), NPA), 무게추g=150); R['이음띠_없음_150g'] = report('날개 이음 띠 없음, 무게추 150 g', new(a, d, W, dict(base, nose=150, noseX=-150, noseN='붐 앞 끝 무게추 ×2', strip=False)), NPA)      # 옆에 적는 값
    R['폰_없음_150g'] = report('폰·받침 48 없음 (선택), 무게추 150 g', [q for q in new(a, d, W, dict(base, nose=150, noseX=-150, noseN='붐 앞 끝 무게추 ×2')) if not q['n'].startswith(('폰 Galaxy', '출력 폰 받침'))], NPA)
    for n_, x_ in (('맨앞', M.TRIM['xmin']), ('맨뒤', M.TRIM['xmax'])): R['배터리_'+n_] = dict(report(f'배터리 {n_} (x0 {x_})', new(a, d, W, dict(base, batx=x_, nose=PICK, noseX=-150, noseN='붐 앞 끝 무게추 ×2')), NPA), 배터리앞끝x=x_)
    q1, q2 = R['배터리_맨앞'], R['배터리_맨뒤']; R['배터리조절'] = dict(이동mm=M.TRIM['xmax']-M.TRIM['xmin'], CG범위=[q1['CG'], q2['CG']], mm당CG=round(M.TRIM['g']/q1['무게g'], 4)); print(R['배터리조절'])
    for k in R:
        if k.startswith(('붐앞끝', 'chosen', '꼬리덮개')): q = R[k]; q['중립점305_한계까지_95'] = round(305-16.32-q['CG_5_50_95'][2], 1); q['한계까지_95'] = round(NPA-16.32-q['CG_5_50_95'][2], 1); q['중립점305_95정적여유'] = round((305-q['CG_5_50_95'][2])/2.04, 1); print(k, q['CG'], q['CG_5_50_95'], '95 % 에서 한계까지', q['한계까지_95'], '/ 중립점 305:', q['중립점305_한계까지_95'], q['95%뒤에서_정적여유'], q['중립점305_95정적여유'])
    (C.ROOT/'results_2m/cg_2m.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
