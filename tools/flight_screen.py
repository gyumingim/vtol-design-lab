"""안 푼 비행 하중을 온 기체 보 모델로 훑어 격자 해석 (FEA) 후보를 고름. python tools/flight_screen.py -> results_2m/flight_screen.json   (먼저 fea_geom)
카본관·알루미늄 봉 = 보 응력 그대로. PLA 자리 = 이미 격자로 푼 경우 (fea_body·fea_local) 의 '하중 x 안전율' 을 그 자리가 견디는 값으로 보고 새 하중과 견줌:
  몸통 단면은 성분 (당김·옆·위·비틀림·굽힘 2) 마다 견디는 값을 푼 경우에서 가장 큰 것으로 잡고 쓰임을 모두 더함 (1 / 합 = 안전율 추정). 순서를 정하는 어림이고 합격 판정이 아님.
가정: 카본 200 MPa (비틀림 전단 50), 7075 450 MPa, 짐 300 g + 짐판 34 g, 에일러론 끝까지 = 그 자리 양력계수 +-0.8·모멘트계수 -0.2 (100 km/h), 프롭 관성 7e-4 kg m2 · 6000 rpm · 기체 도는 빠르기 3 rad/s, 프롭 옆힘 = 추력의 10 %, 몸통 옆 넓이 0.08 m2 x 저항계수 1.0."""
import json, math, datetime, numpy as np
import fea_global as F, fea_core as C
G0 = C.G0; f, _ = F.model(); M0 = F.masses(f); PAY = .334; Mp = M0+[(('f', 235), (202.5, 0, -22.), PAY)]; T1 = F.F1; YB, ZB, ZT = F.YB, F.ZB, F.ZT; vt = F.P['VT']; gm = math.radians(vt['G'])
q100 = .5*1.225*(100/3.6)**2; Sv = vt['c']*vt['bv']/1e6; Fp = 1.2*q100*Sv; X4 = 193.8; XT = vt['TE']-.75*vt['c']
def tail(c, R, L):
    for s, P in ((1, R), (-1, L)):
        for w, k in ((.18, 40), (.4, 110), (.42, 240)): d = {40: 40, 110: 130, 240: 250}[k]; c.add(('v', s, k), (XT, s*d*math.cos(gm), ZT+d*math.sin(gm)), (0, -s*P*w*math.sin(gm), P*w*math.cos(gm)))
    return c
def nose(c, T=45., Q=.8): return c.add(('f', -30), (-94.75, 0, F.p['trZ']), (-T, 0, 0), (-Q*1e3, 0, 0))
def pull(n, M, tw=0., th=True):      # n g, 꼬리가 키놀이 균형을 맞춤
    W = sum(m[2] for m in M)*G0; xc = F.rigidbody(M, np.zeros(3), np.zeros(3))[1][0]; Lt = n*W*(xc-X4)/(XT-X4); c = tail(F.Case(f, M).wing(n*W-Lt, tw), Lt/2/math.cos(gm), Lt/2/math.cos(gm)); return nose(c) if th else c
def ail(c, k=1.):      # 오른쪽 위로, 왼쪽 아래로 (에일러론 자리 y 552~968)
    A = .416*.204; dL = .8*q100*A*k; Mt = .2*q100*A*.204*1e3*k
    for s, u in ((1, 1), (-1, -1)):
        for y in (620, 700, 780, 850, 905.4): c.add(('w', s*y), (X4+20, s*y, F.ZS), (0, 0, u*dL/5), (0, u*Mt/5, 0))      # 에일러론 내림 = 양력 위 + 앞 숙임 모멘트 (+y 축 둘레 = 앞이 내려감)
    return c
LT = {'앞R': (1, -194.8, 1), '앞L': (-1, -194.8, -1), '뒤R': (1, 600.2, -1), '뒤L': (-1, 600.2, 1)}
def hover(T, M, H=(0, 0), gyro=0., c=None):
    c = c or F.Case(f, M)
    for k, t in T.items(): s, x, sp = LT[k]; c.add(('b', s, x), (x, s*YB, ZB+49), (H[0]*t, H[1]*t, t), (gyro*sp*1e3, 0, sp*t*17.))
    return c
al = lambda a, b, c_, d: {'앞R': a*T1, '앞L': b*T1, '뒤R': c_*T1, '뒤L': d*T1}
def side(c, V, g_):      # 옆 돌풍: 몸통 옆힘 + V 판 두 장
    q = .5*1.225*(V*V+g_*g_); n = [k for k in f.key if k[0] == 'f' and -30 <= k[1] <= 590]; [c.add(k, None, (0, q*.08/len(n), 0)) for k in n]; b = math.degrees(math.atan2(g_, V)); cl = min(1.2, 2*math.pi*math.radians(b)*.7); P = cl*q*Sv; return tail(c, -P, P)
W0, Wp = (sum(m[2] for m in M)*G0 for M in (M0, Mp)); GY = 7e-4*628*3
CASES = {
 '짐 + 당김 3.8 g + 앞 모터': pull(3.8, Mp), '짐 + 당김 3.8 g, 앞 모터 끔': pull(3.8, Mp, th=False), '음의 -1.5 g': pull(-1.5, M0), '짐 + 음의 -1.5 g': pull(-1.5, Mp), '짐 + 한쪽만 센 돌풍 3.5 g (좌우 양력 +-30 %)': pull(3.5, Mp, .6),
 '옆 돌풍 15.24 m/s 순항 (1 g)': side(pull(1., M0), 19.2, 15.24), '짐 + 옆 돌풍 15.24 m/s 순항 (1 g)': side(pull(1., Mp), 19.2, 15.24), '짐 + 당김 3.8 g + V 꼬리 요 100 km/h': tail(pull(3.8, Mp), -Fp, Fp), '짐 + 당김 3.8 g + V 꼬리 피치 100 km/h (꼬리 아래로)': tail(pull(3.8, Mp).wing(2*Fp*math.cos(gm)), -Fp, -Fp),
 '에일러론 끝까지 100 km/h + 1 g': ail(pull(1., Mp)), '에일러론 끝까지 100 km/h + 2.5 g': ail(pull(2.53, Mp)), '에일러론 끝까지 100 km/h + 3.8 g': ail(pull(3.8, Mp)),
 '짐 + 호버 100 %': hover(al(1, 1, 1, 1), Mp), '짐 + 요 끝까지 (대각 100 / 20 %)': hover(al(1, .2, .2, 1), Mp), '짐 + 키놀이 끝까지 (앞 100 / 뒤 20 %)': hover(al(1, 1, .2, .2), Mp), '짐 + 키놀이 반대 (앞 20 / 뒤 100 %)': hover(al(.2, .2, 1, 1), Mp), '짐 + 옆놀이 끝까지 (한쪽 100 / 20 %)': hover(al(1, .2, 1, .2), Mp),
 '붐 비틀림: 호버 100 % + 프롭 옆힘 10 % + 자이로': hover(al(1, 1, 1, 1), Mp, (0, .1), GY), '붐 비틀림: 요 끝까지 + 프롭 옆힘 10 % + 자이로': hover(al(1, .2, .2, 1), Mp, (0, .1), GY), '한 모터 멈춤 (앞R 0, 나머지 100 %)': hover(al(0, 1, 1, 1), M0), '천이: 리프트 100 % + 날개 1 g + 앞 모터': hover(al(1, 1, 1, 1), Mp, c=pull(1., Mp)),
}
SEC = {'이음 1-2 (x 80)': (80., ['몸통 1-2 이음 (고리)'], '이음12_접착'), '배터리 뚜껑 자리 (x 150)': (150., ['배터리 뚜껑 구멍 둘레'], None), '이음 2-3 (x 311.5)': (311.5, ['몸통 2-3 이음'], '이음23_접착'), '몸통 3 (x 379)': (379., ['몸통 3'], None), '몸통 4 (x 465)': (465., ['몸통 4 (꼬리관)'], None)}
def cut(E, x):      # 단면 힘 6개 (x 에서 시작하는 몸통 요소)
    for (a, b, *_, nm), (fa, fb) in zip(f.el, E):
        if nm == '몸통 껍질' and abs(f.X[a][0]-x) < .1: return np.array(fa)
    raise KeyError(x)
BF = json.loads((C.ROOT/'results_2m/fea_body.json').read_text(encoding='utf8'))['칸 3.0 mm 고침: 카본다리']; LF = json.loads((C.ROOT/'results_2m/fea_local.json').read_text(encoding='utf8')); OLD, _i = F.cases(f, M0); CAP = {}
for n, (x, rg, bd) in SEC.items():
    v = []
    for k, r in BF['경우'].items():
        s = min(q['안전율'] for a in rg for q in r['부위'][a].values()); s = min([s]+[q['안전율']/2*1.5 for q in r[bd].values() if isinstance(q, dict) and '안전율' in q]) if bd else s; v.append(np.abs(cut(OLD[k].E, x))*s)      # 접착은 목표가 2 라 2/1.5 만큼 깎아 PLA 1.5 와 같은 자로
    CAP[n] = np.max(v, 0)
def cp(nm, key):      # 부품: 하중 x 안전율 의 가장 작은 값 (하중이 큰 경우만, 방향 따로)
    o = {1: [], -1: []}
    for h, r in LF[nm].items():
        for k, q in r['경우'].items():
            for v in [max(key(q), key=abs)]: o[1 if v > 0 else -1].append((abs(v), abs(v)*min(q['층 사이']['안전율'], q['층 안']['안전율'])))
    return {s: min(b for a, b in v if a > .4*max(x for x, _ in v)) for s, v in o.items() if v}
sg = lambda h: h['입구굽힘Nm']*(1 if h['힘N'][2] > 0 else -1)
HUB = cp('붐 허브', lambda q: [sg(q['하중']['앞']), sg(q['하중']['뒤'])]); ROOT = cp('날개 뿌리 (핀·껍질)', lambda q: [q['하중']['비틀림Nm']]); BND = cp('날개 뿌리 휨 (스파 따라)', lambda q: [q['스파곡률_1_m']]); VTB = cp('V 꼬리 가운데 블록', lambda q: [q['하중'][s]['이음굽힘Nm'] for s in ('오른쪽', '왼쪽')])
REF = {}      # 호버 때 허브 입구 굽힘 부호 = 위로
def look(c):
    c.run(); o = dict(가속도_g=(c.a/G0).round(2).tolist(), 받침반력N=round(c.react, 3)); st = {}
    for k, v in c.stress().items(): lim = 450. if '봉' in k else 200.; st[k] = dict(MPa=float(v[0]), 비틀림전단=float(v[2]), 안전율=round(min(lim/max(v[0], .01), (250. if '봉' in k else 50.)/max(v[2], .01)), 2), 자리=v[1])
    o['관'] = st; e = {}
    for n, (x, *_) in SEC.items(): r = np.abs(cut(c.E, x))/CAP[n]; e[n] = dict(안전율_추정=round(float(1/max(r.sum(), 1e-6)), 2), 큰_성분=['당김', '옆', '위아래', '비틀림', '굽힘(옆축)', '굽힘(위축)'][int(r.argmax())])
    o['몸통'] = e; hb = {}; fj = {}; tq = 0.
    for (a, b, q, m, nm), (fa, fb) in zip(f.el, c.E):
        if '붐관' in nm:
            tq = max(tq, abs(fa[3])/1e3)
            for nd, v in ((a, fa), (b, fb)):
                k = [kk for kk, i in f.key.items() if i == nd][0]
                if k[2] in (131, 315) and '안쪽' in nm: hb[k[1:]] = (math.hypot(v[4], v[5])/1e3, v[4])
    for (a, b), (Fo, Mo) in c.link.items():
        if a[0] == 'b' and b[0] == 'b': fj[f'{"오른" if a[1] > 0 else "왼"}쪽 {"앞" if a[2] < 207 else "뒤"}'] = dict(굽힘Nm=round(float(math.hypot(Mo[1], Mo[2]))/1e3, 2), 비틀림Nm=round(float(abs(Mo[0]))/1e3, 2), 전단N=round(float(math.hypot(Fo[1], Fo[2])), 1))
    o['접이 관절'] = fj; REF.update({} if REF else {k: 1 if v[1] > 0 else -1 for k, v in hb.items()}); hs = [(v[0]/HUB[1 if v[1]*REF[k] > 0 else -1], v[0]) for k, v in hb.items()]; u, hm = max(hs); o['허브'] = dict(굽힘Nm=round(hm, 2), 안전율_추정=round(1/u, 2)); o['붐 비틀림Nm'] = round(tq, 2)
    pin = max((abs(float((lk[0][2]))) for (a, b), lk in c.link.items() if a == ('f', 266)), default=0); tw = max(abs(float(lk[1][1])) for (a, b), lk in c.link.items() if b[0] == 'pin' and a[0] == 'w')/1e3; o['날개 뿌리 핀'] = dict(핀힘N=round(pin, 1), 안전율_추정=round(min(ROOT.values())/max(pin*F_ARM, .01), 2))
    kp = max(abs(np.hypot(fa[4], fa[5]))/(m['E']*q['I'])*1e3 for (a, b, q, m, nm), (fa, fb) in zip(f.el, c.E) if '안쪽 스파' in nm and abs(f.X[a][1]) >= 45); o['날개 뿌리 휨'] = dict(곡률_1_m=round(float(kp), 3), 안전율_추정=round(min(BND.values())/kp, 2))
    vb = max(math.hypot(fa[4], fa[5])/1e3 for (a, b, q, m, nm), (fa, fb) in zip(f.el, c.E) if 'V 판 관' in nm); o['V 꼬리 블록'] = dict(굽힘Nm=round(vb, 2), 안전율_추정=round(min(VTB.values())/max(vb, .01), 2))
    al_ = [(v['안전율'], k) for k, v in st.items()]+[(v['안전율_추정'], k) for k, v in e.items()]+[(o[k]['안전율_추정'], k) for k in ('허브', '날개 뿌리 핀', '날개 뿌리 휨', 'V 꼬리 블록')]; o['가장 약한 셋'] = sorted(al_)[:3]; return o
_r = LF['날개 뿌리 (핀·껍질)']; _q = [q['하중'] for r in _r.values() for q in r['경우'].values()]; F_ARM = float(np.median([abs(h['비틀림Nm'])/h['핀힘N'] for h in _q if h['핀힘N'] > 20]))
if __name__ == '__main__':
    look(hover(al(1, 1, 1, 1), M0)); print('견디는 값 (추정): 허브', HUB, '뿌리 비틀림', ROOT, '휨', BND, 'V', VTB, '팔', F_ARM); R = {}
    chk = OLD['당김 3.8 g + 앞 모터'].stress()['안쪽 스파 Ø20/18'][0]; print('이미 푼 3.8 g 스파', chk, '새 함수로 같은 경우', pull(3.8, M0).run().stress()['안쪽 스파 Ø20/18'][0])
    V_ = {}      # 이미 격자로 푼 비행 경우로 어림이 얼마나 나쁜 쪽인지 봄
    for k in ('당김 3.8 g + 앞 모터', '호버 100 % (4개 모두)', '호버 한 모터만 100 % (나머지 55 % 호버)', 'V 꼬리 피치 100 km/h + 3.8 g', 'V 꼬리 요 100 km/h (옆미끄럼)'):
        o = look(OLD[k]); b = BF['경우'][k]; t = {}
        for n, (x, rg, bd) in SEC.items(): s = min(q['안전율'] for a in rg for q in b['부위'][a].values()); s = min([s]+[q['안전율']*.75 for q in b[bd].values() if isinstance(q, dict) and '안전율' in q]) if bd else s; t[n] = (o['몸통'][n]['안전율_추정'], round(s, 2))
        for a, n in (('허브', '붐 허브'), ('날개 뿌리 핀', '날개 뿌리 (핀·껍질)'), ('날개 뿌리 휨', '날개 뿌리 휨 (스파 따라)'), ('V 꼬리 블록', 'V 꼬리 가운데 블록')): q = [r['경우'][k] for r in LF[n].values()][0]; t[a] = (o[a]['안전율_추정'], round(min(q['층 안']['안전율'], q['층 사이']['안전율']), 2))
        V_[k] = {a: dict(어림=x, 격자해석=y) for a, (x, y) in t.items()}; print('확인', k, t)
    for k, c in CASES.items(): R[k] = o = look(c); print(k, o['가속도_g'], '반력', o['받침반력N'], '|', o['가장 약한 셋'], '| 관절', max(v['굽힘Nm'] for v in o['접이 관절'].values()), '비틀림', o['붐 비틀림Nm'], flush=True)
    json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=F.P['git'], 재현='python tools/fea_geom.py; python tools/flight_screen.py', 입력=dict(몸통해석=BF['made']), 뜻=__doc__, 견디는값=dict(허브Nm=HUB, 뿌리비틀림Nm=ROOT, 휨곡률=BND, V블록Nm=VTB, 몸통단면={k: v.round(0).tolist() for k, v in CAP.items()}), 어림_확인=V_, 경우=R)), open(C.ROOT/'results_2m/flight_screen.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
