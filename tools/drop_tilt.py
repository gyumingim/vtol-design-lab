"""기울어진 착지: 단단한 기체 + 다리 스프링 4개를 시간에 따라. python tools/drop_tilt.py [결과 json]   (fea_geom·fea_global 의 무게 목록을 씀)
기체는 안 휘는 것으로 봄 (붐·스파가 휘면 힘이 조금 줄어 나쁜 쪽). 다 눌린 뒤 = 400 N/mm (추정). 기울기 = 그만큼 기운 채 돌지 않고 내려옴."""
import fea_core as C, fea_global as FG, legs2 as L2, numpy as np, math, json, sys, datetime
f, _ = FG.model(); M = FG.masses(f); G0 = C.G0; ST = L2.SUS['st']
def sim(v, pay=0., mg=0., ms=.2, ring=8., pitch=0., roll=0., d=1, kb=400., T=.4, dt=2e-5):      # v m/s, mg 땅 마찰 (d = +1 뒤로 끎), pitch + = 앞발 먼저
    m = np.array([q[2] for q in M]+[pay]); r = np.array([q[1] for q in M]+[(202.5, 0, -22.)], float); W = m.sum(); c = (m[:, None]*r).sum(0)/W; e = (r-c)/1e3; Iy = (m*(e[:, 0]**2+e[:, 2]**2)).sum(); Ix = (m*(e[:, 1]**2+e[:, 2]**2)).sum(); P = np.array([((L2.LEG[k]['foot']-c[0])/1e3, s*L2.FY/1e3, (L2.ZG-c[2])/1e3) for k in ('front', 'rear') for s in (1, -1)])
    X, Fu, Fd, _ = L2.suscurve(mg, ms, ring); z = 0.; zd = -v; th, ph = math.radians(pitch), math.radians(roll); td = pd = 0.; z -= (P[:, 0]*th+P[:, 1]*ph+P[:, 2]).min(); best = np.zeros(4); gm = foot = st = 0.
    for i in range(int(T/dt)):
        s = -(z+P[:, 0]*th+P[:, 1]*ph+P[:, 2])*1e3; sd = -(zd+P[:, 0]*td+P[:, 1]*pd)*1e3; x = np.clip(s, 0, None); n = np.interp(x, X, Fu); u = np.interp(x, X, Fd); N = np.where(s > 0, (u+(n-u)*.5*(1+np.tanh(sd/30)))*np.minimum(x/.3, 1)+np.maximum(x-X[-1], 0)*kb, 0); F = N.sum()
        if F/W/G0 > gm: gm = F/W/G0; best = N
        foot = max(foot, N.max()); st = max(st, x.max()); zd += (F/W-G0)*dt; td += ((N*P[:, 0]).sum()-d*mg*(N*P[:, 2]).sum())/Iy*dt; pd += (N*P[:, 1]).sum()/Ix*dt; z += zd*dt; th += td*dt; ph += pd*dt
        if i > 3000 and F == 0 and zd > 0: break
    return dict(땅반력g=round(gm, 1), 발하나N=round(foot), 발하나g=round(foot/W/G0, 2), 눌림mm=round(st, 1), 바닥닿음=bool(st > X[-1]), 발마다N=[round(float(q)) for q in best])
def limit(**k):      # 다 눌리지 않는 가장 빠른 내려오기 km/h
    a, b = .3, 3.
    for _ in range(9):
        c = (a+b)/2
        if sim(c, **k)['바닥닿음']: b = c
        else: a = c
    return round(a*3.6, 1)
if __name__ == '__main__':
    R = {}
    for pn, pay in (('빈 기체', 0.), ('짐 320 g', C.PAY)):
        for nm, k in (('수평', {}), ('앞뒤 5도', dict(pitch=5.)), ('앞뒤 5도 (뒷발 먼저)', dict(pitch=-5.)), ('옆 5도', dict(roll=5.)), ('앞뒤 3도 + 옆 3도 (한 발 먼저)', dict(pitch=3., roll=3.)), ('앞뒤 5도 + 옆 5도 (한 발 먼저)', dict(pitch=5., roll=5.))):
            R[f'{pn}, {nm}'] = r = dict(스프링_바닥까지_kmh=min(limit(pay=pay, **k), limit(pay=pay, ms=.1, ring=2., **k)), **{f'{v} km/h, 땅마찰 {mg}': sim(v/3.6, pay, mg, .2 if mg < .6 else .25, **k) for v in (3.6, 5., 7.7) for mg in (0., .3, .7)}); print(pn, nm, json.dumps(r, ensure_ascii=False), flush=True)
    if len(sys.argv) > 1: json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 경우=R), open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
