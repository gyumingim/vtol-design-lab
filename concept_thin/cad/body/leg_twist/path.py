"""끼우는 길 찾기: 뼈대 (발 포함) 를 B1 에, B2 를 꼬리관을 따라. bash ../../lap.sh body path.py"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1])); from check import *
Fr = frame(); b1, b2 = load('B1'), load('B2'); L = lambda D, m, d: {k: round(v, 1) for k, q in D.items() if (v := ov(q.translate(d), m)) > .3}
for dx in (60, 50, 45, 40, 35, 32, 29, 26, 23, 20, 17, 14, 12, 10, 8, 6, 4, 3, 2, 1, 0):
    ok = [dz for dz in np.arange(0, 9.1, .5) if not L(Fr, b1, (dx, 0, dz))]; print('B1 dx', dx, 'ok dz', ok, flush=True)
T = carbon(); T = T['TAIL']+T['꼬리관 겉 덧관']; still = dict(Fr, B1=b1, TAIL=T, C45=cparts()['C45'])
for dx in (0, 1, 2, 3, 5, 7, 10, 13, 16, 20, 25, 30, 35, 40, 50, 60, 70, 80, 90, 100, 110):
    base = -.0371*max(dx-13, 0); ok = [round(d, 2) for d in np.arange(-2.5, 1.6, .25) if not any(ov(b2.translate((dx, 0, base+d)), m) > .3 for m in still.values())]
    print('B2 dx', dx, 'base', round(base, 2), 'ok extra', ok, '' if 0. in ok else [(k, round(v, 1), where(b2.translate((dx, 0, base)), m)[0]) for k, m in still.items() if (v := ov(b2.translate((dx, 0, base)), m)) > .3], flush=True)
