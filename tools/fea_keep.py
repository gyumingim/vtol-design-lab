"""12-25 fea_local.py 를 그대로 돌리되 변위장을 저장 (읽는 법이 바뀌어도 다시 풀지 않게). python tools/fea_keep.py leg h=3 → FEA_WORK/keep_<칸 재료 지문>.npz (격자) + _<번호>.npy (변위, 응력을 읽은 차례)"""
import sys, hashlib, json, runpy, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import fea_core as C, fea_grid as Q, numpy as np
st = Q.Grid.stress; ID = {}
def stress(g, u, cells=None):
    if cells is None:
        k = ID.get(id(g))
        if k is None or k[0] is not g: k = ID[id(g)] = [g, hashlib.md5(g.Ee.tobytes()).hexdigest()[:8], 0]; np.savez_compressed(C.WORK/f'keep_{k[1]}.npz', lo=g.lo, h=g.h, n=g.n, D=g.D, ck=g.ck, con=g.con, cx=g.cx, Ee=g.Ee, skin=g.skin, cov=g.cov, E=g.E, X=g.X); print('  변위 저장', f'keep_{k[1]}', flush=True)
        np.save(C.WORK/f'keep_{k[1]}_{k[2]:02d}.npy', np.asarray(u, np.float32)); k[2] += 1
    return st(g, u, cells)
Q.Grid.stress = stress; f = str(pathlib.Path(__file__).with_name('fea_local.py')); sys.argv[0] = f; runpy.run_path(f, run_name='__main__')
