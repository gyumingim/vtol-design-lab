"""C4 꼬리관 앞 받침 (옆판 사이). x 260 면을 바닥에 세워 뽑음. python make_c4.py"""
from jcom import *; Q, F = C['c4'], C['fit']; (x0, x1), (z0, z1), Y = Q['x'], Q['z'], Q['y']; ax = lambda x: np.array([x, 0., G.tube_z(x)])
def build():
    c = G.tube_z(241.); r = Q['ring']/2; slab = L.box((x0, -100, 0), (x1, 100, 200)); k = 2.
    side = [(Y, z0+k), (Y, z1-k), (Y-k, z1), (21, z1), (12.5, c+r*.6), (12.5, c-r*.6), (21, z0), (Y-k, z0)]
    s = L.fuse(L.common(L.cyl(ax(x0-5), ax(x1+5), 2*r), slab), *[L.prism([(x0, m*y, z) for y, z in side], (x1-x0, 0, 0)) for m in (1, -1)]); n, ny = Q['notch']; t = [L.cyl(ax(x0-9), ax(x1+9), 28+F['glue'])]
    for m in (1, -1):
        t.append(L.prism([(x0-1, m*ny, 0), (n, m*ny, 0), (n+2.4, m*(Y+.3), 0), (x0-1, m*(Y+.3), 0)], (0, 0, 200)))      # 옆판 안쪽 덧판 2 mm 자리 (뒤 끝은 45도)
        t += [L.cyl((x, m*(Y+1), z), (x, m*18.6, z), F['insert']) for x, z in Q['screws']]
        t.append(L.prism([(x0-1, m*y, z) for y, z in ((26.6, c-4.6), (26.6, c+4.6), (22.5, c+7), (18.6, c+3), (18.6, c-3), (22.5, c-7))], (x1-x0+2, 0, 0)))      # 가벼움 구멍
    s = L.one(L.cut(s, *t)); assert L.valid(s); return s
if __name__ == '__main__':
    s = build(); m = brep(s); mods = [('ring', cyl(ax(x0-1), ax(x1+1), 28.3+5.5), 'solid')]+[(f'boss{j}{a}', cyl((x, a*(Y+1), z), (x, a*17.6, z), 9.4), 'solid') for j, (x, z) in enumerate(Q['screws']) for a in (1, -1)]
    scr = {f'screw_{j}{"LR"[a > 0]}': add(cyl((x, a*(h := 32.5 if x > 232 else 35.0), z), (x, a*(h-12), z), 3), cyl((x, a*h, z), (x, a*(h+3), z), 5.5)) for j, (x, z) in enumerate(Q['screws']) for a in (1, -1)}
    save('C4', m, np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0.]]), mods, step=s, ref={k: arr(q) for k, q in scr.items()})
