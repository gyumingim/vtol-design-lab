"""F10 형상 민감도. 한 번에 하나만 바꿈, 같은 씨앗. python sens.py -> results/F10.json"""
import pin, sys, time; from tests import *; from tests import _B; import landing as LD, trim as TR
LX = MM.LIFTX; mid = (LX[0]+LX[1])/2; hw = (LX[1]-LX[0])/2; arm = lambda k: (mid-hw*k, mid+hw*k)
V = {'기준': {}, **{f'모터 바깥 기울임 {t}도': dict(tilt=float(t)) for t in (1, 2, 3, 4, 5, 6, 8, 10, 12)}, '앞 쌍 뒤로·뒤 쌍 앞으로 3도': dict(tilt_fa=3.), '앞 쌍 뒤로·뒤 쌍 앞으로 5도': dict(tilt_fa=5.),
     **{f'꼬리 넓이 {k}': dict(tail=k) for k in (.8, 1.2, 1.4)}, **{f'무게중심 {d:+d} mm (뒤 +)': dict(dcg=float(d)) for d in (-10, -5, 5, 10)}, '모터 앞뒤 간격 -10 %': dict(liftx=arm(.9)), '모터 앞뒤 간격 +10 %': dict(liftx=arm(1.1)), '모터 쌍을 뒤로 13 mm (무게중심에 맞춤)': dict(liftx=(LX[0]+13, LX[1]+13)), '붐 간격 -10 %': dict(booml=317.), '붐 간격 +10 %': dict(booml=388.),
     **{f'다리 반폭 {y} mm': dict(footy=float(y)) for y in (90, 150, 180, 220)}, '다리 앞뒤 간격 +60 mm': dict(footx=(91., 314.)), '다리 반폭 150 + 앞뒤 +60': dict(footy=150., footx=(91., 314.)), '18인치 토크 계수 -20 %': dict(qt=.8), '18인치 토크 계수 +20 %': dict(qt=1.2), '공력 요 (Cn) -40 %': dict(aero_scale=[1, 1, 1, 1, 1, .6]), '공력 요 (Cn) +40 %': dict(aero_scale=[1, 1, 1, 1, 1, 1.4]), '회전 관성 -15 %': dict(Iscale=.85), '회전 관성 +15 %': dict(Iscale=1.15)}
CK = ('tilt', 'tilt_fa', 'liftx', 'booml')
def stat(P):
    x, e = TR.solve(P, np.zeros(3)); m, h = TR.margin(P, x); T = P.kT*x[2:6]**2; pw = float(sum(np.interp(t, P.pT, P.pc) for t in T)); L = {a: TR.limit(P, a+180)[0] for a in range(0, 360, 45)}; al = np.radians(np.array([2., 4.])); sm = []
    for a_ in al: F, M = aero(P, 19.17*np.array([np.cos(a_), 0, np.sin(a_)]), np.zeros(3), np.array([0., -2., -2.]), 1.); sm.append((F[2], M[1]))
    return dict(요여유Nm=[round(q, 2) for q in m], 호버모터최대몫=round(h, 3), 호버전기W=round(pw), 정적옆바람mps=[L[90], L[270]], 정적가장약한mps=min(L.values()), 정적여유_pct시위=round(100*(sm[1][1]-sm[0][1])/(sm[1][0]-sm[0][0])/P.cref, 1))
def main():
    J = []; R = {}
    for n, v in V.items():
        c = {k: v[k] for k in CK if k in v}; J += [dict(tag=[n, 'w', a, u], plant=v, ctl=c, fly=dict(h=10., T=20., score=12., wind=(-u*np.cos(np.radians(a)), -u*np.sin(np.radians(a)), 0, 0), seed=SEED+u*100+a)) for a in (45, 90, 135, 270) for u in range(4, 17)]
        J += [dict(tag=[n, 'm', p, i], plant=dict(v, payload=p), ctl=c, fly=dict(h=30., T=130., prog=(0, 3, 15, 3, 1, 1), wind=w, seed=SEED+i)) for p in (0., .32) for i, w in enumerate(((0, 0, 0, 0), (3, 3, 4.2, 1), (-4, 0, 4, 1)))]
    r = pmap(J, chunk=6)
    for n, v in V.items():
        q = [x for x in r if x['tag'][0] == n]; lim = {}
        for a in (45, 90, 135, 270):
            L = 3
            for x in sorted([x for x in q if x['tag'][1] == 'w' and x['tag'][2] == a], key=lambda x: x['tag'][3]):
                if okh(x['S']): L = x['tag'][3]
                else: break
            lim[a] = L
        S = np.array([x['S'] for x in q if x['tag'][1] == 'm']); R[n] = dict(stat(plant_(**v)), 모의버티는바람mps=lim, 모의가장약한mps=min(lim.values()), 천이_잃음=int((S[:, 0] != 0).sum()), 천이_받음각최대=round(float(S[:, 13].max()), 1), 천이_높이손실m=round(float(-S[:, 11].min()), 2), 천이_모터최대몫=round(float(S[:, 14].max()), 2)); print(n, R[n], flush=True)
    with mp.Pool(2) as pool:
        for n, v in V.items():
            if n.startswith(('공력', '18인치', '꼬리', '회전')) : continue
            N = 600; D = LD.batch(range(N), {k: x for k, x in v.items()}, pool=pool); g = lambda c: D[:, LD.ix[c]]; t = int((g('result') != 0).sum()); b = int((g('tilt_max_deg') > 15).sum()); R[n]['착지'] = dict(n=N, 넘어짐=t, 넘어짐_95구간=wil(t, N), 기울기15도넘음=b, 기울기15도넘음_95구간=wil(b, N), 한발최대힘95=round(float(np.percentile(g('foot_peak_N'), 95))), 옆속도95=round(float(np.percentile(g('v_side'), 95)), 2), 최대기울기99=round(float(np.percentile(g('tilt_max_deg'), 99)), 1), 땅반력g95=round(float(np.percentile(g('Ftot_peak_N')/6.938/G, 95)), 2)); print(n, R[n]['착지'], flush=True)
    save('F10', dict(뜻='정적 = trim.py (제어기 없음, 1/4 m/s 칸), 모의 = F2 기준 (1 m/s 칸, 4방향). 꼬리 넓이는 어림 (plant.build 의 tail). 착지 = landing.py 와 같은 600번 (같은 씨앗)', 표=R))
if __name__ == '__main__': t = time.time(); main(); print(round(time.time()-t), 's')
