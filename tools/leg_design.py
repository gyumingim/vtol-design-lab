"""12-25 행정 50 mm 다리 (RS 121-214 두 개 직렬, 예압 58 N) 로 7.2 km/h 착지한 휘는 기체의 가장 큰 힘 = 부품마다 쓰는 설계 하중. 정적 15.6 g 와 같은 자리·같은 방법으로 읽어 견줌. 스프링 +-10 %.
관절 = 접이 관절 자리 붐관 끝 휨 (N·m), 스파 = 가운데 스파 (y 40 밖) 휨, 몸통 = 껍질 단면 휨 (구간별, 앞 x<130 / 가운데 / 뒤 x>270). 발 = 발 하나 누름·끌림, 가로대 M = 끌림 x (발 ~ 가로대 높이). 계산값, 실물 시험 전. python tools/leg_design.py [json]"""
import sys, json, math, datetime, numpy as np, fea_global as F, fea_core as C, leg_stroke as LS
f, _ = F.model(); M0 = F.masses(f); M = M0+[(('f', min((k[1] for k in f.key if k[0] == 'f'), key=lambda x: abs(x-202.5))), (202.5, 0, -22.), C.PAY)]; inv = {i: k for k, i in f.key.items()}; Wp = sum(q[2] for q in M)
def grp(a, b, nm):
    x = (f.X[a][0]+f.X[b][0])/2; ka = inv[a]
    if nm == '붐관 Ø25/23 바깥쪽' and min(abs(f.X[a][0]-1.25), abs(f.X[a][0]-416.75)) < .01: return '관절 '+('앞' if x < 207 else '뒤')
    if nm.startswith('붐관') and '안쪽' in nm and (abs(f.X[a][0]-131) < .1 or abs(f.X[a][0]-315) < .1): return '붐관 허브 옆 '+('앞' if x < 207 else '뒤')
    if nm.startswith('안쪽 스파') and max(abs(f.X[a][1]), abs(f.X[b][1])) > 40.1: return '스파'
    if nm == '몸통 껍질': return '몸통 '+('앞' if x < 130 else '가운데' if x < 270 else '뒤')
    if nm.startswith('꼬리관'): return '꼬리관'
G = {}
for j, (a, b, q, m, nm) in enumerate(f.el):
    k = grp(a, b, nm)
    if k: G.setdefault(k, []).append(j)
print({k: len(v) for k, v in G.items()}); sub = sorted({j for v in G.values() for j in v})
def el(u, j): a, b = f.el[j][:2]; k, T, R = f.Ke[j]; v = k@(T@np.r_[u[6*a:6*a+6], u[6*b:6*b+6]]); return -v[:6], v[6:]
def rd(u, o):
    for k, J in G.items():
        for j in J:
            for n, e in zip(f.el[j][:2], el(u, j)):
                if k == '스파' and abs(f.X[n][1]) < 40: continue
                if k.startswith('관절') and abs(f.X[n][0]-(1.25 if '앞' in k else 416.75)) > .1: continue
                m = math.hypot(e[4], e[5])/1e3
                if m > o.get(k, (0,))[0]: o[k] = (round(m, 2), [round(float(x)) for x in f.X[n]], [round(float(x), 1) for x in e[:3]]+[round(float(x)/1e3, 2) for x in e[3:]])
    return o
R = {}; O, _i = F.cases(f, M0); Z0 = F.ZG
for k, c in O.items():
    if '15.6' in k and '짐' in k or 'V 꼬리' in k or '당김' in k or '호버' in k: R['정적 '+k] = rd(c.u, {})
def prn(k): print(k, {a: (b[0] if isinstance(b, tuple) else b) for a, b in R[k].items()}, flush=True)
[prn(k) for k in R]
F.ZG = Z0-25.
for sn, q in (('', 1.), (' 스프링-10%', .9), (' 스프링+10%', 1.1)):
    for dn, sv, mu in (('곧게', None, 0.), ('앞으로 끌림', (-3., 0), .4), ('뒤로 끌림', (3., 0), .4), ('옆 끌림', (0, 3.), .4)):      # 이름 = LAND 와 같은 뜻: slide 의 반대쪽으로 힘. 아래에서 부호 확인
        h = []; r = F.drop_sus(f, M, 2., (*LS.curve(50., 57.9*q, 148.2*q, mu, .2, 8.), 1.), T=.16, slide=sv, mu=mu, hist=h); V = h[0]; o = {}; ff = 0.; fm = 0.
        for t, qq, _r, fc, fr in h[1:]: rd(V@qq, o); ff = max(ff, fc.max()); lat = np.hypot(fr[:, 0], fr[:, 1]); fm = max(fm, float((lat*(136.75-np.minimum(r['눌림mm'], 50.)*np.minimum(fc/max(fc.max(), 1e-9), 1))).max())/1e3)
        k = f'행정50{sn} {dn}'; R[k] = dict(땅g=r['땅반력_최대_g'], 발N=round(float(ff)), 네발N=round(r['땅반력_최대_g']*Wp*C.G0), 끌림N=round(float(ff*mu)), 가로대Nm=round(fm, 1), 눌림=r['눌림mm'], 바닥=r['다눌림'], 스파안전율=r['스파안전율'], 끌림부호=[round(float(x)) for x in max((fr.sum(0) for _, _, _, _, fr in h[1:]), key=lambda v: abs(v).max())], **o); prn(k)
if len(sys.argv) > 1: json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 성분='N Vy Vz (N), T My Mz (N·m), 요소 국소 축', 경우=R)), open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
