"""C 모듈 부품 (C45: 꼬리관 받침) 의 지금 모양을 out/ref_*.npz 로 베껴 둠: B2, 뒤 덮개가 비켜야 할 자리와 겹침 검사에 씀. python refs.py"""
from body_lib import *; import pickle
for n in ('C45',):
    if not (HERE.parent/'joints/out'/f'{n}.pkl').exists():      # 중간 파일이 없으면: 베껴 둔 것이 지금 STL 과 같은지만 봄
        import trimesh; a, b = trimesh.load(HERE.parent/f'joints/stl/{n}.stl').volume, load('ref_'+n).volume(); print(n, '베껴 둔 것 그대로 씀, 부피 차이 mm3', round(a-b, 2)); assert abs(a-b) < 1; continue
    m = pickle.load(open(HERE.parent/'joints/out'/f'{n}.pkl', 'rb'))['air']; v, f = m[:2]; q = Manifold(Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32))); assert q.status() == m3.Error.NoError; save('ref_'+n, q); print(n, np.round(q.bounding_box(), 1).tolist())
