"""검증 시험 V1~V12. python verify.py -> results/verify.json. 합격선은 PREREG.md 1절 (돌리기 전에 정함)."""
import pin, json, time, datetime, sys, numpy as np; from scipy.integrate import solve_ivp
import plant as B; from plant import *
R = {}; Z4, Z5, Z6 = np.zeros(4), np.zeros(5), np.zeros(6)
def rec(k, ok, **v): R[k] = dict(ok=bool(ok), **{a: (float(b) if np.isscalar(b) and not isinstance(b, (str, bool, np.bool_)) else b) for a, b in v.items()}); print(k, 'PASS' if ok else 'FAIL', v, flush=True)
def go(P, y, T, dt=1e-3, duty=Z4, dfr=0., srv=np.zeros(3), wind=np.zeros(3), Vb=23., fail=Z5, ext=Z6):
    FN, c = np.zeros(4), np.zeros(4)
    for i in range(int(round(T/dt))): y = step(P, y, dt, duty, dfr, srv, wind, Vb, fail, ext, FN, c)
    return y
A = load_aero(); P = build(aero=A); V0 = P._replace(rho=1e-12, qd=np.zeros(3)); up = lambda y: rotm(y[6:10])
# V1 자유 낙하
y = go(V0, y0(pos=(0, 0, -100), vel=(3, 0, 0)), 2.); rec('V1 자유낙하 (공기 없음)', abs(y[2]+100-.5*G*4) < 1e-6*20 and abs(y[0]-6) < 1e-6, 떨어진m=y[2]+100, 이론m=.5*G*4)
# V2 제자리: 추력 = 무게
def trimw(P):
    A_ = np.zeros((3, 4))
    for i in range(4):
        f, m, Q, T = motorT(P, np.concatenate([y0(), []]) if 0 else ytest(P, i), np.eye(3), np.zeros(3), i, 10.); A_[:, i] = [-f[2], m[0], m[1]]
    return A_
def ytest(P, i, w=300.): y = y0(); y[13+i] = w; return y
a = trimw(P)/300**2; w2 = np.linalg.lstsq(np.vstack([a, np.array([1, 1, -1, -1])*1e-4]), np.array([P.m*G, 0, 0, 0]), rcond=None)[0]; om = np.sqrt(w2); T4 = P.kT*w2; mf = MF.fit(); d = [(P.R*(P.kQ*q/P.Kt+P.I0)+P.Kt*np.sqrt(q))/23. for q in w2]
y = y0(); y[13:17] = om; dy = deriv(P._replace(qd=np.zeros(3)), y, np.array(d), 0., np.zeros(3), np.zeros(3), 23., Z5, Z6, Z4*1, Z4*1); hand = P.m*G/(1-P.opt[0])
rec('V2 정지 호버 추력=무게', abs(T4.sum()/hand-1) < .001 and np.abs(dy[3:6]).max() < .002*G and np.abs(dy[10:12]).max() < .02, 추력합N=T4.sum(), 무게N=P.m*G, 남는가속=np.abs(dy[3:6]).max(), 남는각가속=np.abs(dy[10:12]).max(), 모터별g=(T4/G*1e3).round(0).tolist(), 듀티=np.round(d, 3).tolist(), 회전수rpm=(om*30/np.pi).round(0).tolist())
# V3 관성 토크: 아는 토크 -> 각가속도 (손 계산과)
bad = 0
for k in range(3):
    e = np.zeros(6); e[3+k] = 1.; dy = deriv(V0, y0(), Z4, 0., np.zeros(3), np.zeros(3), 23., Z5, e, Z4*1, Z4*1); bad = max(bad, np.abs(P.I@dy[10:13]-e[3:]).max())
rec('V3 관성 토크 (I w점 = M)', bad < 1e-9, 최대오차Nm=bad)
# V4 공중 회전: 각운동량·에너지 보존, scipy DOP853 과 비교
y = y0(pos=(0, 0, -500), om=(2., 3., 1.5)); e = go(V0, y, 10.); Hn = lambda y: rotm(y[6:10])@(P.I@y[10:13]); K = lambda y: .5*y[10:13]@P.I@y[10:13]; s = solve_ivp(lambda t, q: deriv(V0, q, Z4, 0., np.zeros(3), np.zeros(3), 23., Z5, Z6, Z4*1, Z4*1), (0, 10), y, method='DOP853', rtol=1e-11, atol=1e-12); sy = s.y[:, -1]
rec('V4 각운동량·회전 에너지 보존 (10 s)', np.linalg.norm(Hn(e)-Hn(y))/np.linalg.norm(Hn(y)) < 1e-6 and abs(K(e)/K(y)-1) < 1e-6, 각운동량변화=np.linalg.norm(Hn(e)-Hn(y))/np.linalg.norm(Hn(y)), 에너지변화=K(e)/K(y)-1)
rec('V4b 다른 풀이 (scipy DOP853) 와 자세·각속도 차이', np.abs(e[6:13]-sy[6:13]).max() < 1e-5, 최대차이=np.abs(e[6:13]-sy[6:13]).max())
# V5 활공비: 조종면으로 트림 잡고 곧은 활공 -> 표의 L/D. 좌우 대칭 (무게중심 y = 0) 으로: 실제 기체는 피토 39 g 때문에 y 3.5 mm 라 손 놓으면 나선으로 돎 (첫 실행에서 봄)
from scipy.optimize import fsolve
def glide(P, V, dfr0=0.):
    Pg = P._replace(fp=np.concatenate([P.fp[:8], [0.]]))
    def f(x):
        th, ga, el = x; y = y0(vel=(V*np.cos(ga), 0, V*np.sin(ga)), eul=(0, np.degrees(th), 0)); y[19:21] = el; d = deriv(Pg, y, Z4, 0., np.array([0, el, el]), np.zeros(3), 23., Z5, Z6, Z4*1, Z4*1); return [d[3], d[5], d[11]]
    return fsolve(f, [.0, .15, -2.], full_output=True)
P_ = P; P = build(aero=A, cg_y=0.); V = 19.17; x, _, ier, _ = glide(P, V); th, ga, el = x; al = np.degrees(th+ga); Pg = P._replace(fp=np.concatenate([P.fp[:8], [0.]])); F, M = aero(Pg, np.array([V*np.cos(np.radians(al)), 0, V*np.sin(np.radians(al))]), np.zeros(3), np.array([0., el, el]), 1.); a_ = np.radians(al); LD = (-F[2]*np.cos(a_)+F[0]*np.sin(a_))/(-F[0]*np.cos(a_)-F[2]*np.sin(a_))
y = y0(pos=(0, 0, -400), vel=(V*np.cos(ga), 0, V*np.sin(ga)), eul=(0, np.degrees(th), 0)); y[18:21] = [0, el, el]; e = go(Pg, y, 20., 2e-3, srv=np.array([0, el, el])); gr = (e[0]-y[0])/(e[2]-y[2])
rec('V5 활공비 (시간 적분 = 표 L/D)', ier == 1 and abs(gr/LD-1) < .01, 활공비=gr, 표LD=LD, 받음각=al, 승강타=el, 옆으로m=e[1])
P = P_
# V6 에너지 장부: 공기 힘이 한 일 = 역학 에너지 변화
y = y0(pos=(0, 0, -300), vel=(18, 1, 0), eul=(5, 4, 0), om=(.2, .1, .1)); E = lambda y: .5*P.m*y[3:6]@y[3:6]-P.m*G*y[2]+K(y); W = 0.; q = y.copy(); dt = 1e-3; f = lambda q: (lambda FM: (rotm(q[6:10])@FM[0])@q[3:6]+FM[1]@q[10:13])(aero(Pg, rotm(q[6:10]).T@q[3:6], q[10:13], q[18:21], 1.))
for i in range(5000):
    p0 = f(q); q2 = go(Pg, q, dt, dt); p1 = f(q2); W += .5*dt*(p0+p1); q = q2
rec('V6 에너지 장부 (5 s 활공)', abs((E(q)-E(y)-W)/W) < .002, 에너지변화J=E(q)-E(y), 공기가한일J=W)
# V7 부호
S = {}; ai = lambda v, sf=(0, 0, 0), w=(0, 0, 0): aero(P, np.array(v, float), np.array(w, float), np.array(sf, float), 0.)
S['에일러론 + -> 오른쪽 구름'] = ai((19, 0, 1), (5, 0, 0))[1][0] > ai((19, 0, 1))[1][0]; S['두 러더베이터 아래 -> 머리 숙임'] = ai((19, 0, 1), (0, 5, 5))[1][1] < ai((19, 0, 1))[1][1]; S['오른쪽 위·왼쪽 아래 -> 코 왼쪽'] = ai((19, 0, 1), (0, -5, 5))[1][2] < 0
S['바람 오른쪽에서 -> 코 오른쪽 (바람개비)'] = ai((19, 3, 1))[1][2] > 0; S['제자리에서 옆바람 -> 코가 바람 쪽'] = ai((.01, 8, 0))[1][2] > 0; S['받음각 커지면 머리 숙임'] = ai((19, 0, 2.5))[1][1] < ai((19, 0, 1))[1][1]; S['구름 감쇠'] = ai((19, 0, 1), w=(1, 0, 0))[1][0] < 0; S['피치 감쇠'] = ai((19, 0, 1), w=(0, 1, 0))[1][1] < ai((19, 0, 1))[1][1]; S['요 감쇠'] = ai((19, 0, 1), w=(0, 0, 1))[1][2] < 0; S['뒤바람도 앞으로 민다'] = ai((-8, 0, 0))[0][0] > 0; S['위로 가면 아래로 끌림'] = ai((0, 0, -5))[0][2] > 0
mm = [motorT(P, ytest(P, i), np.eye(3), np.zeros(3), i, 10.) for i in range(4)]; S['앞오른쪽 모터 -> 왼쪽 구름·머리 듦·코 오른쪽'] = mm[0][1][0] < 0 and mm[0][1][1] > 0 and mm[0][1][2] > 0; S['뒤왼쪽 -> 오른쪽 구름·숙임·코 오른쪽'] = mm[1][1][0] > 0 and mm[1][1][1] < 0 and mm[1][1][2] > 0; S['앞왼쪽 -> 코 왼쪽'] = mm[2][1][2] < 0; Pt = build(aero=A, tilt=5.); mt = [motorT(Pt, ytest(Pt, i), np.eye(3), np.zeros(3), i, 10.)[1][2] for i in range(4)]; S['바깥 기울임 -> 요 커짐 (부호 같음)'] = all(abs(b) > abs(a[1][2])*1.5 and b*a[1][2] > 0 for a, b in zip(mm, mt)); y = y0(); y[17] = 900.; y[3] = 0; dy = deriv(P, y, Z4, .85, np.zeros(3), np.zeros(3), 23., Z5, Z6, Z4*1, Z4*1); S['앞 프롭 -> 앞으로, 머리 듦 (축이 무게중심 아래), 왼쪽 구름'] = dy[3] > 0 and dy[11] > 0 and dy[10] < 0
rec('V7 부호 (%d개)' % len(S), all(S.values()), 표={k: bool(v) for k, v in S.items()})
# V8 모터: 정상 상태가 제조사 표와, 앞 프롭 제자리
yy = y0(pos=(0, 0, -50)); Tm = []; rows = np.array(json.loads((H/'inputs/mn501s_kv360_p18x61.json').read_text(encoding='utf8'))['rows'])
for r in rows[[5, 10, 17, 18, 19]]:
    y = yy.copy(); y[13:17] = 300
    for i in range(1500):
        y = step(P._replace(m=1e6, I=P.I*1e6, Iinv=P.Iinv*1e-6), y, 1e-3, np.full(4, r[0]/100), 0., np.zeros(3), np.zeros(3), r[1], Z5, Z6, Z4*1, Z4*1); y[0:3] = yy[0:3]; y[3:6] = 0
    Tm.append(float(P.kT*y[13]**2/G*1e3/r[2]-1))
rec('V8 모터 추력 (50~100 %) 제조사 표와', np.abs(Tm).max() < .05, 차이pct=(100*np.array(Tm)).round(1).tolist())
def tau(a, b):
    y = yy.copy(); y[13:17] = a; h = []
    for i in range(1500): y = step(P._replace(m=1e6, I=P.I*1e6, Iinv=P.Iinv*1e-6), y, 1e-3, np.full(4, b), 0., np.zeros(3), np.zeros(3), 23., Z5, Z6, Z4*1, Z4*1); y[0:6] = yy[0:6]; h.append(y[13])
    h = np.array(h); return float((np.abs(h-h[-1]) < abs(a-h[-1])*np.exp(-1)).argmax()*1e-3)
R['모터 시정수'] = dict(올릴때s=tau(420., .75), 내릴때s=tau(520., .5)); print(R['모터 시정수'])
# V9 프롭 모델: 옆으로 가는 공기에서 유입 = Glauert, 수직 상승에서 추력 감소
f0 = rotor(P, 420., 0., 0., 0., 1., 1.); f1 = rotor(P, 420., 0., 0., 3., 1., 1.); f2 = rotor(P, 420., 12., 0., 0., 1., 1.); f3 = rotor(P, 420., 0., 0., -2., 1., 1.); lh = np.sqrt(f0[0]/(2*P.rho*np.pi*P.rT**2)); rec('V9 프롭 모델 (제자리 = kT w^2, 오르면 줄고 옆으로 가면 늚)', abs(f0[0]/(P.kT*420**2)-1) < .005 and f1[0] < f0[0] < f3[0] and f2[0] > f0[0], 제자리N=f0[0], 상승3=f1[0], 옆12=f2[0], 하강2=f3[0], 유입mps=lh, 원판면힘N=f2[2], 이상동력대비효율=f0[0]*lh/(f0[1]*420))
# V10 다리 접촉: drop_tilt.py (따로 만든 평면 적분) 와 같은 낙하
def drop(P, v, pitch=0., roll=0., T=.4, dt=1e-4, first=True):
    y = y0(eul=(roll, -pitch, 0)); Rm = rotm(y[6:10]); y[2] = -max((Rm@f)[2] for f in P.feet); y[5] = v; FN, c = np.zeros(4), np.zeros(4); g = st = ft = 0.
    for i in range(int(T/dt)):
        y = step(P, y, dt, Z4, 0., np.zeros(3), np.zeros(3), 23., Z5, Z6, FN, c); g = max(g, FN.sum()/P.m/G); st = max(st, c.max()); ft = max(ft, FN.max())
        if first and i*dt > .06 and FN.sum() == 0 and y[5] < 0: break      # drop_tilt.py 와 같은 멈춤: 처음 튀어 오를 때까지
    return dict(땅반력g=round(g, 2), 눌림mm=round(st*1e3, 2), 발하나N=round(ft), y=y)
Pd = V0._replace(mu=0.); ref = json.loads((MM.LEGS/'results_2m/drop_tilt.json').read_text(encoding='utf8'))['경우']; rows = []
for nm, k, pi, ro in (('빈 기체, 수평', '3.6 km/h, 땅마찰 0.0', 0, 0), ('빈 기체, 수평', '5.0 km/h, 땅마찰 0.0', 0, 0), ('빈 기체, 앞뒤 5도', '3.6 km/h, 땅마찰 0.0', 5, 0), ('빈 기체, 옆 5도', '3.6 km/h, 땅마찰 0.0', 0, 5), ('빈 기체, 앞뒤 3도 + 옆 3도 (한 발 먼저)', '3.6 km/h, 땅마찰 0.0', 3, 3)):
    k = k if k in ref[nm] else k.replace('5.0', '5'); q = ref[nm][k]; m = drop(Pd, float(k.split()[0])/3.6, pi, ro); rows.append(dict(경우=nm+' '+k, 우리g=m['땅반력g'], drop_tilt_g=q['땅반력g'], 우리mm=m['눌림mm'], drop_tilt_mm=q['눌림mm']))
rec('V10 착지 다리 (drop_tilt.py 와)', all(abs(r['우리mm']-r['drop_tilt_mm']) < 1.5 for r in rows), 표=rows)
# V11 떨어뜨린 뒤 멈춤: 땅 반력 합 = 무게
y = drop(P._replace(mu=.35), 1.0, T=3., first=False)['y']; FN, c = np.zeros(4), np.zeros(4); deriv(P, y, Z4, 0., np.zeros(3), np.zeros(3), 23., Z5, Z6, FN, c); rec('V11 착지 뒤 정지: 땅 반력 = 무게', abs(FN.sum()/(P.m*G)-1) < .01, 반력N=FN.sum(), 무게N=P.m*G, 남은속도=np.linalg.norm(y[3:6]))
# V12 시간 칸 절반 (열린 고리: 자세 흔들린 천이 비행 3 s, 바람, 모터) + scipy
def ol(dt): y = y0(pos=(0, 0, -100), vel=(12, 1, 0), eul=(3, 4, 0), om=(.1, .1, .1)); y[13:17] = 400; return go(P, y, 3., dt, duty=np.array([.55, .56, .55, .56]), dfr=.8, srv=np.array([2., -3., -2.]), wind=np.array([-3., 2., 0]))
a, b, c = ol(2.5e-3), ol(1.25e-3), ol(6.25e-4); s = solve_ivp(lambda t, q: deriv(P, q, np.array([.55, .56, .55, .56]), .8, np.array([2., -3., -2.]), np.array([-3., 2., 0]), 23., Z5, Z6, Z4*1, Z4*1), (0, 3), (lambda y: (y.__setitem__(slice(13, 17), 400), y)[1])(y0(pos=(0, 0, -100), vel=(12, 1, 0), eul=(3, 4, 0), om=(.1, .1, .1))), method='LSODA', rtol=1e-9, atol=1e-10, max_step=.01); sy = s.y[:, -1]; L = np.linalg.norm(b[:3]-np.array([0, 0, -100.]))
rec('V12 시간 칸 2.5 -> 1.25 -> 0.625 ms, scipy LSODA', np.abs(b[:3]-c[:3]).max()/L < .001 and np.abs(b[:3]-sy[:3]).max()/L < .001, 자리차_2p5=np.abs(a[:3]-c[:3]).max(), 자리차_1p25=np.abs(b[:3]-c[:3]).max(), scipy차=np.abs(b[:3]-sy[:3]).max(), 간거리m=L, 자세차=np.abs(b[6:10]-sy[6:10]).max())
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), aero=dict(sha=A['sha'], made=A['made'], 판=A['ver']), 모두합격=all(v.get('ok', True) for v in R.values()), 시험=R), open(H/'results/verify.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
print('모두', all(v.get('ok', True) for v in R.values()))
