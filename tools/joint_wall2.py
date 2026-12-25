"""12-25 (사) PLA 띠 + 이음 양쪽 L2 mm 만 껍질 벽 2줄 (0.98 mm). joint_tape 와 같은 2차원 풀이. 시편이 모자랄 때 쓸 예비안. 계산값"""
import sys; sys.path.insert(0, 'tools'); import joint_tape as J
kw = dict(t=.6, Et=3000., Gt=1111., steps=(15., 11., 7.))
for L in (0., 20., 25., 30.):
    R = [J.run(3.77, 1.52, G, L2=L, **kw) for G in (.0275, .055, .11)]; print('벽 2줄', L, [a['버티는배수'] for a in R], R[1]['필요한힘에서'], flush=True)
print('25, 칸 반', J.run(3.77, 1.52, .055, L2=25., dy=.125, **kw), flush=True); print('띠 없이 벽 1줄 멀리', 3.77/.49)
