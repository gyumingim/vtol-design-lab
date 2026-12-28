"""꺾쇠 B9 의 두 관 둘레에 들어갈 풀의 부피 (mm3) 와 g. python ../runjob.py 13 gluevol.py -> out/gluevol.json"""
import legparts as LG; from body_lib import *; import datetime
RHO_E = 1.10      # g/cm3, 굳은 에폭시. 가정 (작은 쪽으로 잡음)
E = LG.Q['elbow']; R = {}
for i, c in enumerate('FR'):
    M, u = LG.frame(i); inv = np.linalg.inv(np.vstack([M, [0, 0, 0, 1]]))[:3]; m = load('B9'+c).transform(inv); y0, y1 = E['sleeve_y0']-LG.H['bar_y'], max(E['sleeve_y1'], E['clip_y'])-LG.H['bar_y']
    S = lambda v: tuple(u*v); T0 = LG.TU['leg_s0']
    leg = lambda a, b: cyl(S(a), S(b), 26.)-cyl(S(a-1), S(b+1), 20.)      # 관 겉에서 3 mm 까지의 고리
    ring_v = lambda a, b, d: (lambda q: q.volume()-(q^m).volume())(cyl(S(a), S(b), d)-cyl(S(a-1), S(b+1), 20.))
    # 풀 자리 = 각도 줄마다 관 겉에서 살까지의 틈 (1.9 mm 넘으면 열린 곳이라 안 셈)
    import trimesh; q = m.to_mesh(); t = trimesh.Trimesh(q.vert_properties[:, :3], q.tri_verts, process=False)
    def gap(P0, ax, a, b, n=96, h=.5):
        e = np.array([0, 0, 1.]); k = np.cross(e, ax); ss = np.arange(a+h/2, b, h); th = 2*np.pi*np.arange(n)/n; O = []; Dn = []
        for s in ss:
            for f in th: d = np.cos(f)*e+np.sin(f)*k; O.append(P0+ax*s+d*9.9); Dn.append(d)
        O, Dn = np.array(O), np.array(Dn); loc, ir, _ = t.ray.intersects_location(O, Dn, multiple_hits=False); g = np.full(len(O), np.nan); g[ir] = np.linalg.norm(loc-O[ir], axis=1)-.1; g[g > 1.9] = np.nan; g = g.reshape(len(ss), n); return ss, g
    vol = lambda g, h=.5: float(np.nansum(np.pi*((10+g)**2-100)/g.shape[1])*h)
    s1, g1 = gap(np.zeros(3), u, T0, E['socket_s']); s2, g2 = gap(np.zeros(3), np.array([0, 1., 0]), y0, y1)
    tp = lambda g: g[:, [k for k in range(96) if min(k, 96-k)*360/96 <= 35]]
    r = dict(다리쪽=vol(g1), 다리쪽_구멍_안쪽_s13_24=vol(g1[s1 < 24]), 다리쪽_위틈_s13_24=float(np.nansum(np.pi*((10+tp(g1[s1 < 24]))**2-100)/96)*.5), 가로관쪽=vol(g2), 가로관_위틈=float(np.nansum(np.pi*((10+tp(g2))**2-100)/96)*.5), 주입구멍_하나=0.)
    R['B9'+c] = {k: dict(mm3=round(v), g=round(v*RHO_E/1000, 2)) for k, v in r.items() if v}; R['B9'+c]['살이_없는_줄_%'] = [round(100*float(np.isnan(g).mean()), 1) for g in (g1, g2)]; R['B9'+c]['틈_가운데값'] = [round(float(np.nanmedian(g)), 3) for g in (g1, g2)]
R['받침 holder 60 mm'] = dict(mm3=round(np.pi/4*(20.3**2-400)*60), g=round(np.pi/4*(20.3**2-400)*60*RHO_E/1000, 2)); R['made'] = datetime.datetime.now().isoformat(timespec='seconds'); R['가정'] = '굳은 에폭시 1.10 g/cm3, 관 겉 20.0, 구멍은 도면대로'
json.dump(R, open(OUT/'gluevol.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(json.dumps(R, ensure_ascii=False, indent=0))
