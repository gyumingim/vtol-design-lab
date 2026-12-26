"""C5 꼬리관 뒤 받침 (뒤집힌 U), C7 핀 속 마개. python make_c5.py C5|C7"""
import sys; from jcom import *; F = C['fit']; ax = lambda x: np.array([x, 0., G.tube_z(x)])
def c5():
    Q = C['c5']; (x0, x1), (z0, z1), Y = Q['x'], Q['z'], Q['y']; r = 14+F['glue']/2; zc = G.tube_z(307.); slab = L.box((x0, -99, 0), (x1, 99, 200)); k = 2.
    cr = [(Y, z0), (Y, 80), (18, z1-1.5), (13, z1), (-13, z1), (-18, z1-1.5), (-Y, 80), (-Y, z0)]; s = L.prism([(x0, y, z) for y, z in cr], (x1-x0, 0, 0)); t = [L.cyl(ax(x0-9), ax(x1+9), 2*r), L.box((x0-1, -10.6, z0-20), (x1+1, 10.6, zc))]
    for m in (1, -1): t += [L.cyl((286, m*20.8, 72), (286, m*40, 72), 14.4)]+[L.cyl((x, m*(Y+1), z), (x, m*17.6, z), F['insert']) for x, z in Q['screws']]
    s = L.one(L.cut(s, *t)); assert L.valid(s); m = brep(s); mods = [('ring', cyl(ax(x0-1), ax(x1+1), 28.3+5.5), 'solid')]+[(f'boss{j}{a}', cyl((x, a*(Y+1), z), (x, a*16.6, z), 9.6), 'solid') for j, (x, z) in enumerate(Q['screws']) for a in (1, -1)]
    v, _ = arr(m); print('몸통 겉까지 최소 mm', round(float(-G.f_center(v).max()), 2)); scr = {f's{j}{a}': cyl((x, a*18.5, z), (x, a*38.5, z), 3) for j, (x, z) in enumerate(Q['screws']) for a in (1, -1)}
    save('C5', m, np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0.]]), mods, step=s, ref={k_: arr(q) for k_, q in scr.items()})
def c7():      # 핀 속 마개만 남음 (잠금 나사 인서트 자리, 핀 속 y 38~50). 옛 스파 부싱은 뺌: 핀은 몸통 뒤 블록 B8R 이 받침
    Q = C['c7']
    d, h = Q['plug_D'], Q['plug_L']; p = L.cut(L.cyl((0, 0, 0), (h, 0, 0), d), L.cyl((h/2, 0, d), (h/2, 0, d/2-7.5), F['insert']), L.cyl((h/2, 0, -d), (h/2, 0, d), 2.5)); save('C7_plug', brep(p), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [('a', box((-1, -9, -9), (20, 9, 9)), 'solid')], step=p)
def plug():      # 스파 Ø20/16 속 마개: 옆판 자리 (y ±31.5) 에서 관 벽이 안 찌그러지게. 풀 틈 0.3
    p = L.cyl((0, 0, 0), (20, 0, 0), 15.7); save('SPAR_PLUG', brep(p), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [('a', box((-1, -9, -9), (21, 9, 9)), 'solid')], step=p)
if __name__ == '__main__': dict(C5=c5, C7=c7, PLUG=plug)[sys.argv[1]]()
