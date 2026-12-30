"""전체 무게가 7,280 / 7,350 / 7,450 g 이면 무엇이 먼저 목표 아래로 가나. 착지·비행 하중·C45 비틀림·날개 떨림을 무게마다 다시 풂 (손 계산급, 잰 값 아님).
늘어난 무게를 두는 곳 두 가지: 'bat' = 배터리에 (x bat, 코 납은 0 으로), 'all' = 모든 부품을 같은 비율로.
python runjob.py 15 mass_limit.py [bat|all|ring] [무게 ...]   -> out_mass_<곳>_<무게>.json"""
import sys, json, pathlib, datetime, time; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import layout as X, numpy as np
from layout import *
import hoop, glass, axleg, joints
HERE = pathlib.Path(__file__).resolve().parent; p = json.loads(json.dumps(P)); p['ballast'] = 0; Q, i = packing(p); pos = {r['k']: r['c'] for r in Q if 'c' in r}
OLD = json.load(open(G.HERE/'layout.json', encoding='utf8'))['loads']['landing']['slide']; run0 = hoop.run; hoop.run = lambda p, pt, tg, quick=False: dict(run0(p, pt, tg, quick=True), slide=OLD); RING0 = dict(joints.RING); B0 = 15.1
def twist(p, pt):      # cad/joints/twist_land.py 와 같은 식, 3.6 km/h
    q = p['hoop']; S = .041; P0 = np.array([.207, 0., .073]); mid = np.abs(pt[:,2]) < 1e-9; pt = np.r_[pt[~mid], pt[mid]*[.5, 1, 1, 1]+[0, 0, .0315, 0], pt[mid]*[.5, 1, 1, 1]-[0, 0, .0315, 0]]; R = {}
    for mub, fpk in ((.05, .8), (.15, 1.2)):
        o = axleg.fall(q, pt, hoop.grid(1.), T=.16, fpk=fpk, mub=mub); M, F = glass.cut(o, pt[:,2] > 0, (0, 2), P0); T = M[:,:,1].copy(); Fz = F[:,:,2].copy()
        for k in (0, 1): f = q['foot'][k][1]/1e3; V = (o['F'][:,:,2*k]-o['F'][:,:,2*k+1])*(f-S)/(2*S); rx, rz = q['bar_x'][k]/1e3-P0[0], q['bar_z'][k]/1e3-P0[2]; T += rz*V[:,:,0]-rx*V[:,:,2]; Fz += V[:,:,2]
        for a in (0., .3):
            for fr in (8, 12, 20): R[fr] = max(R.get(fr, 0), round(float(np.abs(glass.sdof(T+(.286-P0[0])*a*Fz, fr, o['dt'])).max()), 1))
    return R
def one(where, target):
    t0 = time.time(); I = [dict(q) for q in X.items(p, pos)]; m = sum(q['m'] for q in I); d = target-m
    if where == 'bat': b = next(q for q in I if q['grp'] == '배터리' or q['n'].startswith('배터리')); print('배터리 줄:', b['n'], b['m'], b['x'], flush=True); b['m'] += d
    else: [q.update(m=q['m']*target/m) for q in I]
    M, x, z = cg(I); pt, tg = points(p, I); L = loads(p, I); S = G.ref()[0]/1e6; W = M/1e3*9.81; k = (M/7046)**1.5
    jl = L['joint_loads']['3.6']; J = L['joints']; f = jl['boom']/B0
    out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), where=where, mass=round(M, 1), added=round(d, 1), cg=[round(x, 1), round(z, 1)], TW100=round(4*4644/M, 3), TW80=round(1.86*7028.5/M, 3), hover_A=round(44*k, 1), stall_kmh=round(float(np.sqrt(2*W/1.225/S/p['clmax']))*3.6, 1), joint_loads=L['joint_loads'], cases=[{a: b for a, b in c.items() if a != 'frame'} for c in L['landing']['cases']], frame={c['case']: c['frame'] for c in L['landing']['cases']}, legs=L['landing']['legs'], joints=J, hand=L['hand'], fly={a: b for a, b in L['cases'].items() if '착지' not in a}, twist=twist(p, pt))
    import flutter as FL; FL.PT, FL.TG, FL.MT = pt, tg, M/1e3; out['wing_flutter'] = {bc: {a: b for a, b in FL.summ(FL.wing, FL.WR, 120, bc=bc).items() if a in ('flutter_kmh', 'diverge_kmh', 'below_120')} for bc in ('대칭', '반대칭')}
    out['s'] = round(time.time()-t0); (HERE/f'out_mass_{where}_{target:.0f}.json').write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float), encoding='utf8'); print('끝', where, target, out['s'], '초', out['cg'], out['twist'], out['wing_flutter'], flush=True)
def ring(target):      # 붐 고리 (x 165, 302) 가 받는 힘, cad/joints/ring_load.py 와 같은 식. 모든 부품을 같은 비율로 늘림
    I = [dict(q) for q in X.items(p, pos)]; m = sum(q['m'] for q in I); [q.update(m=q['m']*target/m) for q in I]; pt, tg = points(p, I); C = json.load(open(HERE/'joints/params.json', encoding='utf8')); a_, b_ = [float(np.mean(r))/1e3 for r in C['hub']['rings']]; f = r = 0.
    for side in (1, -1):
        C0 = cutset(p, pt, tg, side)[1]
        for mub, fpk in ((.05, .8), (.15, .8), (.15, 1.2)):
            o = axleg.fall(p['hoop'], pt, hoop.grid(1.), T=.16, fpk=fpk, mub=mub); R = []
            for k in ('붐 앞 허브 끝', '붐 뒤 허브 끝'): c = C0[k]; M, F = glass.cut(o, c['sel'], (), c['at']); M, F = glass.sdof(M, c['fr'], o['dt']), glass.sdof(F, c['fr'], o['dt']); R.append((M[...,1], F[...,2], c['at'][0]))
            (Ma, Fa, xa), (Mb, Fb, xb) = R; Pf = (Ma-(xa-b_)*Fa+Mb-(xb-b_)*Fb)/(b_-a_); f = max(f, float(abs(Pf).max())); r = max(r, float(abs(Fa+Fb-Pf).max()))
    print('고리', target, '앞', round(f, 1), '뒤', round(r, 1), 'N, 손 식 안전율', round(20/(.16*max(f, r)*14/42), 3), '(기준 1.8)', flush=True)
if __name__ == '__main__': [(ring(float(a)) if sys.argv[1] == 'ring' else one(sys.argv[1], float(a))) for a in sys.argv[2:]]
