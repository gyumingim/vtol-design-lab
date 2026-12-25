"""12-25 다리 07·08 을 다시 풀지 않고 저장한 변위 (fea_keep) 로 새 겉면 읽기 (fea_surf, 면 안 반지름 1 mm).
python tools/fea_leg_reread.py leg h=3 tag=surf / corner h=1.5 tag=surf
fea_local.py 를 그대로 돌리되 풀이 = 저장한 변위, 읽기 = fea_surf.hot. 격자 재료 지문이 같은 것만 씀."""
import sys, hashlib, runpy, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, pickle
from fea_leg_tw import twall
class S0:
    def free(s): pass
def st(g):
    if not hasattr(g, 'kp_'):
        h = hashlib.md5(g.Ee.tobytes()).hexdigest()[:8]
        g.kp_ = [sorted(C.WORK.glob(f'keep_{h}_*.npy')), 0]; assert g.kp_[0], h
        g.tw = twall(g); print('  저장 변위', h, len(g.kp_[0]), flush=True)
    return g.kp_
def setup(g, *a, **k): st(g); g.S = S0(); return g
def solve(g, F):
    f, i = st(g); n = len(np.reshape(F, (-1, 3*g.nn))); f = f[:n] if n > 1 else f[i:i+1]
    assert len(f) == n, (len(f), n)
    return np.array([np.load(x) for x in f]).astype(float).reshape(n, g.nn, 3)
def stress(g, u, cells=None): st(g)[1] += 1; g.u_ = u; g.fs_ = None; return np.zeros((1, 6))
def hot(g, S, nL, excl=None, R=2., only=None, si=C.S_IN, sl=C.S_LAY):
    if g.fs_ is None:
        g.fs_ = FS.field(g, g.u_); k, S = g.fs_; i = st(g)[1]-1
        if len(sys.argv) > 1 and 'dump' in sys.argv: raw = FS.field(g, g.u_, None, False)[1]; np.savez(C.WORK/f'rr_{g.kp_[0][0].name[5:13]}_{i:02d}.npz', P=g.P[k].astype('f4'), N=g.N[k].astype('f4'), W=g.W[k].astype('f4'), S=S, raw=raw, T=FS.thick(g)[k].astype('f4'), t=FS.solidto(g)[k].astype('f4'))
        bad = FS.read_check(g, excl)
        if bad: print('  못 읽은 곳', bad[:4])
    return FS.hot(g, g.u_, nL, excl, only, R=1., si=si, sl=sl, FS=g.fs_)
Q.Grid.solve_setup, Q.Grid.solve, Q.Grid.stress, Q.hot = setup, solve, stress, hot
# 풀이 때 저장한 이어하기 파일은 읽지도 덮지도 않음
ex = pathlib.Path.exists; pathlib.Path.exists = lambda p, **k: False if p.name.startswith('leg_ck_') else ex(p, **k)
dp = pickle.dump; pickle.dump = lambda o, f, *a: None if 'leg' in getattr(f, 'name', '') else dp(o, f, *a)
