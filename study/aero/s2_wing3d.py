"""2단계 라: 3D 날개 실험과 양력선 모델. (가) FX 63-137 직사각 AR 4, Re 10만 (Ananda 외 AIAA 2012-3026 그림 5b·6 을 눈으로 읽음, ±0.02 / ±0.003), 단면 = UIUC Vol 1 FX63137B. Re 10만 단면 실험은 붙은 가지·떨어진 가지가 둘 다 나옴 -> Re 10만 (떨어진 가지) 과 Re 20만 (붙은 가지) 으로 둘 다 계산. (나) 얇은 판 날개 기울기 = Helmbold 식 (같은 저자 2015 가 AR 4~5 에서 맞다고 함)"""
from aerolib import *
E = dict(a=[-3., 0., 2., 4.2, 5.1, 6., 7., 8.], CL=[.17, .47, .59, .72, .80, .86, .95, 1.05]); ED = dict(a=[0., 5., 10.], CD=[.050, .085, .145])
p = uiuc('FX63137B.DRG', 1); print({k: (len(v), v[0, 0], v[-1, 0]) for k, v in p.items()}); KQ = int(sys.argv[1]) if len(sys.argv) > 1 else 100000; q = p[KQ]; q = np.vstack([[q[0, 0]-6, q[0, 1]-.6, q[0, 2]+.03], q]); c = 1.; L = LLT(4., lambda y: c, lambda y: 0., 60)
cl = lambda a, y: np.interp(a, q[:, 0], q[:, 1]); o = []
for a in sorted(set(E['a'])|set(ED['a'])):
    r = L.solve(a, cl, it=2000, rel=.2); cd = float((np.interp(r['ae'], q[:, 0], q[:, 2])*r['w']).sum())+r['CDi']; o.append(dict(a=a, CL=r['CL'], CD=cd, 잔차=r['res'], 단면각=[float(r['ae'].min()), float(r['ae'].max())])); print(a, round(r['CL'], 3), round(cd, 4), [round(x, 1) for x in o[-1]['단면각']], '자료 밖' if r['ae'].min() < q[0, 0] or r['ae'].max() > q[-1, 0] else '')
m = {d['a']: d for d in o}; dCL = [m[a]['CL']-v for a, v in zip(E['a'], E['CL'])]; s = lambda v: np.polyfit(E['a'][1:], v[1:], 1)[0]; sl = (s(E['CL']), s([m[a]['CL'] for a in E['a']])); dCD = [(m[a]['CD']/v-1)*100 for a, v in zip(ED['a'], ED['CD'])]
H = {}
for AR in (3., 4., 5.): r = [LLT(AR, lambda y: 1., lambda y: 0., 60).solve(a, lambda x, y: 2*np.pi*np.radians(x))['CL'] for a in (0., 2.)]; H[AR] = dict(모델=(r[1]-r[0])/np.radians(2), Helmbold=2*np.pi*AR/(2+np.sqrt(AR**2+4)))
print('dCL', np.round(dCL, 3), '기울기 /도 실험·계산', np.round(sl, 4), 'dCD %', np.round(dCD, 1), H); save(f's2_wing3d_{KQ//1000}k.json', dict(stamp(출처='Ananda 외 2012 그림 5b, 6 (눈으로 읽음)'), 실험=dict(CL=E, CD=ED), 계산=o, dCL=dCL, 기울기=sl, dCD_pct=dCD, 판날개=H))
