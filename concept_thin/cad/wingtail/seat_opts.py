"""안쪽 스파 길이를 고르려고 여러 채움의 단면 굳기를 미리 풂 (seat_ring.fe2) -> out/seat_opts.json. python seat_opts.py"""
from seat_ring import *
i_ = W['inner']; ci = (i_['x'], i_['z']); spx = lambda y: (a+(b-a)*(y-a[1])/(b[1]-a[1]))[[0, 2]]; o = {'air': walls.air_hash()}
def go(nm, cfg, y, sh=.5, RD=0., glued=False, **k):
    c0, r0 = (ci, 10.2) if nm == 'in' else (spx(y), 8.2); v, f = D['W1_L']; v = np.asarray(v, float)[:, [1, 0, 2]]; S = cut(trimesh.Trimesh(v, f, process=False), -y); S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area)
    if nm == 'in': S = S.difference(shapely.Point(*c0).buffer(r0, 64))
    S = S.intersection(shapely.box(c0[0]-28, c0[1]-60, c0[0]+28, c0[1]+60)); S = S if S.geom_type == 'Polygon' else max(S.geoms, key=lambda q: q.area)
    q = [fe2(S, s, RD, tuple(c0), r0, sh, .004, 28., .2, **k) for s in (1, -1)]; m = max(q, key=lambda p: p[0]); r = dict(y=y, s1=round(m[0], 3), k=round(2/(q[0][2]+q[1][2]), 1), at=m[1])
    if glued: g = fe2(S, 1, RD, tuple(c0), r0, sh, .004, 28., .2, glued=True, **k); r.update(s1g=round(g[0], 3), kg=round(1/g[2], 1))
    o.setdefault(f'{nm} {cfg}', []).append(r); print(nm, cfg, r, flush=True); (HERE/'out/seat_opts.json').write_text(json.dumps(o, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__':
    for bd in (0., 3., 4.1, 5.): go('in', f'B{bd:g}', 412.5, sh=1.85, band=bd); go('out', f'B{bd:g}', 412.5, sh=1.85, band=bd, glued=True)
    for bd in (0., 4.1): go('out', f'S{bd:g}', 412.5, sh=1.85, band=bd, pad=(17., 30.), glued=True)
    for y in (421., 450., 480.): go('in', 'T', y)
    for y in (431., 455., 475., 493.):
        for n, k in (('R', {}), ('R2', dict(pad=(22., .95))), ('R3', dict(pad=(22., 1.4))), ('P', dict(pad=(17., 30.)))): go('in', n, y, RD=25.4, **k)
