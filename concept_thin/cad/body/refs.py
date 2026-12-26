"""C 모듈 부품 (C4, C5, C7) 의 지금 모양을 out/ref_*.npz 로 베껴 둠: B2, 뒤 덮개가 비켜야 할 자리와 겹침 검사에 씀. python refs.py"""
from body_lib import *; import pickle
for n in ('C4', 'C5', 'C7_R', 'C7_L'):
    m = pickle.load(open(HERE.parent/'joints/out'/f'{n}.pkl', 'rb'))['air']; v, f = m[:2]; q = Manifold(Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32))); assert q.status() == m3.Error.NoError; save('ref_'+n, q); print(n, np.round(q.bounding_box(), 1).tolist())
