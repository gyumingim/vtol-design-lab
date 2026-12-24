"""S7 추적: 표본 착지를 보 모델에 직접 넣음 (실제 속도·미끄럼·마찰·기울기). 몸통 x 340~379 단면의 휨, 꼬리관 응력, 접이 관절·허브 굽힘을 시간에 따라. python study_s7/trace_beam.py [개수] -> study_s7/trace_beam.json"""
import sys, json, datetime, time, pathlib, math; R = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(R.parent/'tools'))
import numpy as np, pandas as pd, scipy.linalg as sl, fea_global as F, fea_core as C, legs2 as L
f, _ = F.model(); ORG = f.forces; key = {i: k for k, i in f.key.items()}
IB = next(i for i, (a, b, *_, n) in enumerate(f.el) if n == '몸통 껍질' and f.X[a][0] == 340); HI = {('앞' if x == 131 else '뒤')+('오' if s > 0 else '왼'): next(i for i, (a, b, *_, n) in enumerate(f.el) if n == '붐관 Ø25/23 안쪽' and key[a] == ('b', s, x)) for s in (1, -1) for x in (131, 315)}; IT = [i for i, e in enumerate(f.el) if '꼬리관' in e[4]]
def bodym(E): a, b = E[IB]; t = (361.-340)/39; return [float(a[k]*(1-t)+b[k]*t) for k in (0, 3, 4, 5)]      # N, T, My, Mz (N, N mm) x 361
def tail(E): return max(abs(e[0])/f.el[i][2]['A']+math.hypot(e[4], e[5])*11/f.el[i][2]['I'] for i in IT for e in E[i])
def hub(E): return {k: float(math.hypot(E[i][0][4], E[i][0][5]))/1e3 for k, i in HI.items()}
def run(M, v, vs, mu, roll=0., pitch=0., zeta=.03, steady=False):
    H = []; f.forces = lambda u: (lambda E: (H.append((bodym(E), tail(E), hub(E))), E)[1])(ORG(u)); q = F.drop_sus(f, M, v, L.suscurve(mu if np.hypot(*vs) > 0 else 0., .2, 8.), T=.3 if abs(roll)+abs(pitch) > 0 else .22, slide=vs if np.hypot(*vs) > 0 else None, mu=mu, roll=roll, pitch=pitch, zeta=zeta); f.forces = ORG
    B = np.array([h[0] for h in H]); return dict(g=q['땅반력_최대_g'], 발=q['발하나_최대N'], 꼬리관=max(h[1] for h in H), 관=q['관'] and {k: v[0] for k, v in q['관'].items()}, My=[float(B[:, 2].min()/1e3), float(B[:, 2].max()/1e3)], Mz=float(np.abs(B[:, 3]).max()/1e3), N=[float(B[:, 0].min()), float(B[:, 0].max())], 허브={k: max(h[2][k] for h in H) for k in H[0][2]}, 이력=(B[:, 2]/1e3).round(2).tolist())
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300; M0 = F.masses(f); Mp = M0+[(('f', 235), (202.5, 0, -22.), .32)]; t = time.time(); O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__); cs, _ = F.cases(f, M0)
    O['정적'] = {k: dict(N_T_My_Mz=[round(x/(1 if i == 0 else 1e3), 3) for i, x in enumerate(bodym(c.E))], 꼬리관=round(tail(c.E), 1), 허브={a: round(b, 1) for a, b in hub(c.E).items()}) for k, c in cs.items()}
    N = len(f.X); Mm = np.zeros((6*N, 6*N))
    for k, r, m in M0: i = f.key[k]; d = np.array(r)-f.X[i]; H = np.zeros((3, 6)); H[:, :3] = np.eye(3); H[:, 3:] = -np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]); Mm[6*i:6*i+6, 6*i:6*i+6] += m*H.T@H
    Mm = Mm*1e-3+np.diag(np.tile([1e-7]*3+[1e-3]*3, N)); w, V = sl.eigh(f.K, Mm, subset_by_index=[0, 24]); O['고유진동수_Hz'] = []
    for j in range(25):
        hz = math.sqrt(max(w[j], 0))/2/math.pi
        if hz > 1: E = ORG(V[:, j]); b = bodym(E); O['고유진동수_Hz'].append([round(hz, 1), round(abs(b[2])*1e-3, 1), round(abs(b[3])*1e-3, 1)])
    print(O['고유진동수_Hz'], flush=True)
    O['표준'] = {f'{nm} mu{mu} {v} m/s 미끄럼 {s} zeta{z}': run(Mp, v, (d[0]*s, d[1]*s), mu, zeta=z) for v in (.5, 1.39) for nm, d in (('곧게', (0, 0)), ('앞으로 감', (-1, 0)), ('뒤로 감', (1, 0)), ('옆', (0, 1))) for mu in ((.5, .7) if nm != '곧게' else (0.,)) for s in ((.15, 3.) if nm != '곧게' else (0,)) for z in ((.03, .01, .05) if mu == .7 and s == 3. and v > 1 else (.03,))}
    for k, r in O['표준'].items(): print(k, r['g'], '꼬리관', r['꼬리관'], 'My', [round(x, 1) for x in r['My']], 'Mz', round(r['Mz'], 1), '허브', {a: round(b, 1) for a, b in r['허브'].items()}, flush=True)
    d = pd.read_csv(R.parent.parent/'vtol-design-lab-aero/study/flight/results/landing_samples.csv.gz'); d = d[d.foot_peak_N > 0]; s = d.sample(n, random_state=7); O['표본'] = []
    for _, r in s.iterrows(): q = run(Mp if r.payload_kg > 0 else M0, float(r.v_down), (-float(r.v_fwd_body), float(r.v_right_body)), float(r.mu), roll=float(-r.roll_rel_deg), pitch=float(r.pitch_rel_deg)); q.pop('이력'); O['표본'].append(dict(i=int(r.i), v=float(r.v_down), mu=float(r.mu), vf=float(r.v_fwd_body), vr=float(r.v_right_body), pit=float(r.pitch_rel_deg), rol=float(r.roll_rel_deg), Ftot=float(r.Ftot_peak_N), **q))
    O['초'] = round(time.time()-t); print(O['초'], '초'); json.dump(C.clean(O), open(R/'trace_beam.json', 'w', encoding='utf8'), ensure_ascii=False)
