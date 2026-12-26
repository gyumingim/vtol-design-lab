"""y 411 바깥 날개 휨의 하중 표 -> out/wing_loads.json. python wing_loads.py
양력 나누기 = layout.py 와 같음 (시위와 타원의 평균), 에일러론 = layout.ail_lift (양력선 식, 효과 60 %), 날개 무게 = 슬라이서 부품 무게를 y 범위에 고르게 + 바깥 스파. 꼬리가 아래로 누르면 그만큼 날개가 더 든다."""
import json, pathlib, sys, math, datetime, numpy as np
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parents[1])); import geom as G
L = json.load(open(HERE.parents[1]/'layout.json', encoding='utf8')); M = L['result']['mass']/1e3; g0 = 9.81; cg = L['result']['cg'][0]; V = 100/3.6; q = .5*1.225*V*V; ys = np.arange(1, 1000, 2.); c = np.array([G.at(y)[1] for y in ys]); q4 = np.array([G.at(y)[0] for y in ys])+.25*c; el = np.sqrt(1-(ys/1000)**2); d = c/c.sum()+el/el.sum(); d /= d.sum(); S_ = 2*c.sum()*2/1e6; mac = float((c*c).sum()/c.sum()); VS = 54/3.6; nstall = (V/VS)**2
W = json.load(open(HERE/'params.json', encoding='utf8'))['wing']; SL = json.load(open(HERE/'out/slice.json', encoding='utf8')); P = {k: v for p in SL.values() for k, v in p['parts'].items()}; mass = np.zeros(len(ys))
for n, a, b in (('W1_L', 411, 645), ('W2_L', 645, 820), ('W3_L', 820, 1000), ('A1_L', 560, 760), ('A2_L', 760, 960)): k = (ys > a) & (ys < b); mass[k] += P[n]/k.sum()
k = (ys > 411) & (ys < 904); mass[k] += 1.55*47.1*2/1e3      # 바깥 스파 Ø16/14, 가벼운 쪽 (왼쪽 조각, 서보와 선은 뺌)
def ail(eff=.6, deg=25.):      # layout.ail_lift 와 같은 식
    N = 60; th = np.arange(1, N+1)*np.pi/(N+1); n = np.arange(1, N+1); Y = np.cos(th); cc = np.array([G.at(abs(a)*1e3)[1] for a in Y])/1e3; A = np.array([[np.sin(k*t)*(8/(5.9*u)+k/np.sin(t)) for k in n] for t, u in zip(th, cc)]); a, b, h = W['ail'][0], W['ail'][1], W['ail_u']; tf = np.arccos(2*(1-h)-1); tau = 1-(tf-np.sin(tf))/np.pi; al = np.radians(deg)*tau*eff*np.sign(Y)*((abs(Y) > a/1e3) & (abs(Y) < b/1e3)); K = np.linalg.solve(A, al); return np.array([(K*np.sin(n*np.arccos(y/1e3))).sum() for y in ys])*8*.5*1.225*V*V*2/1e3
DA = ail()
def case(n, da=0., fast=True, y0=411.):
    xl = float((d*q4).sum()); Lt = (n*M*g0*(cg-xl)-(.085*q*S_*mac if fast else 0))/(930-xl); Lw = n*M*g0-min(Lt, 0); f = Lw*d/2+da*DA-n*g0*mass/1e3; m = ys > y0; return dict(M411=round(float((f[m]*(ys[m]-y0)).sum()/1e3), 2), V411=round(float(f[m].sum()), 1), tail_N=round(Lt, 1), Lw_N=round(Lw, 1), lift_only=round(float((Lw*d/2*m*(ys-y0)).sum()/1e3), 2), relief=round(float((n*g0*mass/1e3*m*(ys-y0)).sum()/1e3), 2))
def gust(U): mu = 2*M/S_/(1.225*mac/1e3*4.8); Kg = .88*mu/(5.3+mu); return 1+Kg*1.225*V*4.8*U*S_/(2*M*g0)
if __name__ == '__main__':
    print('S', round(S_, 3), 'mac', round(mac), 'W/S', round(M*g0/S_), '실속으로 막히는 g (100 km/h)', round(nstall, 2), '돌풍 g', {U: round(gust(U), 2) for U in (7.6, 10, 15.2)}, '날개 g', mass[ys > 411].sum().round(1), '에일러론 N', DA.sum().round(1))
    O = {'당김 3.8 g': case(3.8), '3 g + 에일러론 끝까지': case(3., 1), '2.53 g + 에일러론 끝까지': case(3.8*2/3, 1), '3.43 g (실속 한계) + 에일러론': case(nstall, 1), '3.8 g + 에일러론': case(3.8, 1), '1 g + 에일러론': case(1., 1)}
    for k_, v in O.items(): print(k_, v)
    (HERE/'out/wing_loads.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), mass=M, stall_g=round(nstall, 2), gust={str(U): round(gust(U), 2) for U in (7.6, 10, 15.2)}, cases=O), ensure_ascii=False, indent=1, default=float), encoding='utf8')
