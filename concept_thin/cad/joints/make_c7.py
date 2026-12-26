"""C7 핀 속 마개 (잠금 나사 인서트 자리), 스파 속 마개. python make_c7.py C7|PLUG"""
import sys; from jcom import *; F = C['fit']
def c7():      # 핀 관 끝 속 y 124~135, 인서트는 y 129 에서 위를 봄
    Q = C['c7']; i = Q['lock_y']-Q['plug_y'][0]
    d, h = Q['plug_D'], Q['plug_L']; p = L.cut(L.cyl((0, 0, 0), (h, 0, 0), d), L.cyl((i, 0, d), (i, 0, d/2-7.5), F['insert'])); save('C7_plug', brep(p), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [('a', box((-1, -9, -9), (20, 9, 9)), 'solid')], step=p)
def plug():      # 스파 Ø20/16 속 마개: 옆판 자리 (y ±31.5, 길이 20) 와 날개 리브 자리 (y ±115, 길이 12) 에서 관 벽이 안 찌그러지게. 풀 틈 0.3
    for n, h in (('SPAR_PLUG', 20), ('SPAR_PLUG12', 12)): p = L.cyl((0, 0, 0), (h, 0, 0), 15.7); save(n, brep(p), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.]]), [('a', box((-1, -9, -9), (h+1, 9, 9)), 'solid')], step=p)
if __name__ == '__main__': dict(C7=c7, PLUG=plug)[sys.argv[1]]()
