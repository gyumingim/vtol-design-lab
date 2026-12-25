"""12-25 다리 모서리 08: 위·아래 껍질 두께 (0.8 / 1.4 / 2.2 mm) 를 실제 G-code 채움으로 풀고 새 겉면 읽기 (면 안 1 mm) 로 견줌. FILL=<leg08_n.npz> python tools/fea_corner_thick.py corner h=1.5 tag=<n>
자리마다: 전체, 가로대 구멍 입구 테 (접착 스프링이 시작하는 곳), 그 밖. 결과 FEA_WORK/corner_<tag>.json"""
import sys, json, pathlib, runpy; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import os, fea_core as C, fea_grid as Q, fea_surf as FS, fea_refill12, numpy as np      # FEA_N=12: 잔 칸 12
from fea_leg_tw import twall
RIM = lambda x: (np.abs(np.hypot(x[:, 0], x[:, 2])-10.1) < 1.2) & (np.abs(x[:, 1]+9.5) < 2)      # 구멍 입구: 스프링이 뚝 시작하는 모델 자리
TAG = next(a[4:] for a in sys.argv if a.startswith('tag=')); OUT = {}; SV = Q.Grid.solve; ST = {}
def solve(g, F): u = SV(g, F); g.S.free(); ST['i'] = 0; return u
def stress(g, u, cells=None): g.tw = twall(g); g.u_ = u; g.fs_ = FS.field(g, u); return np.zeros((1, 6))
def hot(g, S, nL, excl=None, R=2., only=None, si=C.S_IN, sl=C.S_LAY):
    if R != 2.: return ST['r']
    ex = lambda x: excl(x) | RIM(x); r = FS.hot(g, g.u_, nL, excl, None, R=1., FS=g.fs_); b = FS.hot(g, g.u_, nL, ex, None, R=1., FS=g.fs_); ST['r'] = b; OUT[ST['i']] = dict(전체=r, 입구테빼고=b); ST['i'] += 1; (C.WORK/f'corner_{TAG}.json').write_text(json.dumps(OUT, ensure_ascii=False), encoding='utf8'); return r
RAMP = float(os.environ.get('RAMP', 0)); SP = Q.Grid.spring      # 접착 끝을 비스듬히: 구멍 입구에서 RAMP mm 동안 접착 단단함이 0.1 -> 1 (어림)
if RAMP: Q.Grid.spring = lambda g, p, k, dirs=None: SP(g, p, np.asarray(k)*np.clip((-9.5-p[:, 1])/RAMP, .1, 1), dirs)
Q.Grid.solve, Q.Grid.stress, Q.hot = solve, stress, hot; f = pathlib.Path(__file__).with_name('fea_local.py')
if os.environ.get('CUTB'):      # 센 자리만 0.5 mm 칸으로 (G-code 채움 그대로). CUTB = x0:x1:y0:y1:z0:z1, 뒤에 --cut
    b = [float(v) for v in os.environ['CUTB'].split(':')]; t = f.read_text(encoding='utf8')
    for p_, q_ in (("box=((-13., 14.5), (-24., 10.5), (-27., -3.)), hs=(1.5, .75)", f"box=(({b[0]}, {b[1]}), ({b[2]}, {b[3]}), ({b[4]}, {b[5]})), hs=({os.environ.get('CUTH', '.5')},)"), ("        g = Q.Grid(V, F, h=h, walls=P['LEGW'], rho=P['LEGF'], lay=(AX08, LAY8), name=f'08 센 자리 {h}')", "        __import__('fea_refill12').N = int(round(h/.125)); g = Q.Grid(V, F, h=h, walls=P['LEGW'], rho=P['LEGF'], lay=(AX08, LAY8), org=(0, 0, 0), name=f'08 센 자리 {h}'); Q.refill(g, np.load(FILL), 'corner'); g.Ee = np.maximum(g.Ee, 3.)")): assert t.count(p_) == 1, p_; t = t.replace(p_, q_)
    f = f.with_name(f'_cut_{TAG}.py'); f.write_text(t, encoding='utf8')
f = str(f); sys.argv[0] = f; runpy.run_path(f, run_name='__main__')
