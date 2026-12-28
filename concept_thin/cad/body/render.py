"""그림. python ../runjob.py 13 render.py [nose|front|rear|all|inside] -> png/"""
from render_lib import *
def nose():
    import nose as N; z = N.ZT; mot = cyl((-94, 0, z), (-51, 0, z), 43)+cyl((-100, 0, z), (-94, 0, z), 22)+cyl((-119, 0, z), (-100, 0, z), 6); c, b, t = load('B0'), load('B4'), load('tongueN')
    draw([(c, GREY), (mot, BLK)], (-1, -.8, .5), (0, 0, 1), 'a', '코 덮개 B0'); draw([(c, GREY)], (1, -.7, .4), (0, 0, 1), 'b', 'B0 안쪽'); draw([(b, YEL)], (1, -.8, .7), (0, 0, 1), 'c', '모터 받침 B4 뒤에서'); draw([(c, GREY), (b, YEL), (t, GRN), (mot, BLK)], (0, 0, 1), (0, 1, 0), 'd', '위에서 자른 단면 z 70', clip=box((-200, -99, 70), (99, 99, 200))); sheet('abcd', 'nose')
def front():
    b, c, h = load('B1'), load('CF'), load('HB'); draw([(b, GREY)], (.8, -.7, .9), (0, 0, 1), 'a', '몸통 앞 B1, 뒤 위에서'); draw([(b, GREY)], (-.6, -.7, -.7), (0, 0, 1), 'b', 'B1 앞 아래에서'); draw([(c, YEL), (h, BLU)], (.5, -.6, -.9), (0, 0, 1), 'c', '앞 덮개 CF + 배터리 뚜껑 HB, 밑에서'); draw([(b, GREY), (c, YEL), (h, BLU), (load('B0'), GRN)], (-.7, -.6, .8), (0, 0, 1), 'd', '앞쪽 조립'); sheet('abcd', 'front')
def rear():
    b, c, h, e = load('B2'), load('CR'), load('HA'), load('B3'); draw([(b, GREY)], (-.6, -.7, .9), (0, 0, 1), 'a', '몸통 뒤 B2, 앞 위에서'); draw([(b, GREY)], (.8, -.6, .6), (0, 0, 1), 'b', 'B2 뒤에서'); draw([(c, YEL), (h, BLU)], (-.5, -.6, -.9), (0, 0, 1), 'c', '뒤 덮개 CR + 플러그 뚜껑 HA, 밑에서'); draw([(b, GREY), (c, YEL), (h, BLU), (e, GRN)], (.7, -.7, .8), (0, 0, 1), 'd', '뒤쪽 조립'); sheet('abcd', 'rear')
def allv():
    L = [(load(n), c) for n, c in (('B0', GRN), ('B1', GREY), ('B2', GREY), ('B3', GRN), ('CF', YEL), ('CR', YEL), ('HB', BLU), ('HA', BLU))]; draw(L, (-.7, -.6, .8), (0, 0, 1), 'a', '전체'); draw(L, (0, 0, 1), (0, 1, 0), 'b', '위'); draw(L, (0, -1, 0), (0, 0, 1), 'c', '옆'); draw(L, (.4, -.6, -.9), (0, 0, 1), 'd', '밑'); sheet('abcd', 'all')
def legs():
    import legparts as LG, slice_all as SA; T = [LG.tubes(i) for i in (0, 1)]; car = [(both(m), BLK) for t in T for k, m in t.items() if k in ('가로관', '다리관', '봉')]; body = [(load(n), GREY) for n in ('B0', 'B1', 'B2', 'B3', 'CF', 'CR', 'HB', 'HA')]; pr = [(load(n), GRN) for n in ('B7F', 'B7R')]+[(both(load(n)), YEL) for n in ('B9F', 'B9R')]+[(both(m), YEL) for i in (0, 1) for m in (LG.foot(i), LG.cap(i))]+[(both(t['글라이드']), GREY) for t in T]
    draw(body+pr+car, (-.7, -.8, -.25), (0, 0, 1), 'a', '다리까지'); draw([(load('B7F'), GRN), (both(load('B8F')), YEL)], (-.5, -.7, .7), (0, 0, 1), 'b', '앞 안장 B7F + 블록 B8F'); draw([(load('B8R'), YEL)], (.4, .8, .5), (0, 0, 1), 'd', '뒤 블록 B8R')
    y = LG.H['bar_y']; cut = box((-300, -900, -400), (55., 900, 300)); L = [(load('B9F'), YEL), (LG.foot(0), YEL), (LG.cap(0), GRN)]+[(m, {'스프링': RED, '멈춤고리': GRN, '부싱': BLU, '위고리': BLU, '글라이드': GREY, '오링': RED}.get(k, BLK)) for k, m in T[0].items()]; draw(L, (-1, 0, 0), (0, 0, 1), 'c', '앞 다리 속 (x 55 에서 자름)', clip=cut); sheet('abcd', 'legs')
def inside():
    import check as K; C, E = K.carbon(), K.comps(); L = [(load(n), GREY) for n in ('B1', 'B2', 'B0')]+[(load(n), YEL) for n in ('B4', 'B5', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7')]+[(m, BLK) for m in C.values()]+[(m, BLU) for k, m in E.items() if not k.endswith(('_p', '_f', '_r', 'pwm', 'side', 'plug', '_io'))]+[(m, GRN) for m in K.blocks().values()]+[(m, RED) for m in K.wires().values()]; draw(L, (-.35, -.5, 1), (0, 0, 1), 'a', '덮개를 연 속'); draw(L, (0, 0, 1), (0, 1, 0), 'b', '위에서'); draw(L, (0, -1, 0), (0, 0, 1), 'c', 'y 45 에서 자른 옆', clip=box((-300, -300, 0), (600, -45, 200))); draw([(load(n), YEL) for n in ('B5', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7')], (-.6, -.7, .9), (0, 0, 1), 'd', '속 받침들'); sheet('abcd', 'inside')
def tail():      # 등줄기 끝과 꼬리관: 옆, 비스듬히 뒤에서
    q = next(t for t in IF['tubes'] if t['k'] == 'TAIL'); lim = box((180, -200, 0), (640, 200, 300)); L = [(load(n)^lim, GREY) for n in ('B2', 'B3', 'CR', 'HA')]+[(cyl(q['a'], q['b'], q['OD'])^lim, BLK)]
    draw(L, (0, -1, 0), (0, 0, 1), 'tail_side', '등줄기 끝, 옆에서', H=600); draw(L, (.75, -.55, .35), (0, 0, 1), 'tail_34', '등줄기 끝, 뒤에서 비스듬히'); draw([(load('B3'), GREY), (cyl(q['a'], q['b'], q['OD'])^box((380, -99, 0), (530, 99, 300)), BLK)], (1, -.12, .08), (0, 0, 1), 'tail_end', '등줄기 끝 고리, 뒤에서')
if __name__ == '__main__':
    for n in sys.argv[1:] or ['nose', 'front', 'rear', 'all', 'inside']: {'nose': nose, 'front': front, 'rear': rear, 'all': allv, 'inside': inside, 'legs': legs, 'tail': tail}[n](); print(n, flush=True)
