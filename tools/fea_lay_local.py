"""12-25 V 꼬리 가운데 블록·코 플러그를 G-code 에서 잰 실제 껍질로 다시 풂 (전에는 위아래 껍질을 벽 두께만큼 참으로 둠).
V 블록: PLA 벽 3줄 1.32, 위아래 2겹 0.4, 채움 15 %, 층 = x. 코 플러그: PETG 벽 5줄 2.22, 위아래 6겹 1.2, 채움 40 %, 층 = x. 읽기 = fea_surf (겉면, 1 mm 평균).
python tools/fea_lay_local.py vblock|plug h=1.5 [nw=12] [old] -> FEA_WORK/lay_<이름>_<h>_<n>.json. 계산값, 실물 시험 전."""
import sys, os, json; A = sys.argv[1:]; o = {a.split('=')[0]: a.split('=')[1] for a in A if '=' in a}; NM = A[0]; h = float(o.get('h', 2)); n = int(o.get('nw', round(h/.5))); sys.argv = ['x']
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, fea_local as L
I0, S0 = Q.Grid.__init__, Q.Grid.stress; W, LY = dict(vblock=(2.64, .4), plug=(4.44, 1.2))[NM]; LY = float(o.get('ly', LY)); W = float(o.get('w', W)); RH = o.get('rho'); SFX = ''.join(f'_{k}{o[k]}' for k in ('ly', 'w', 'rho') if k in o)      # ly, w, rho = 고침 견줌
def init(g, *a, **k): k.update(n=n, walls=W, **(dict(rho=float(RH)) if RH else {})); 'old' in A or k.update(lay=(0, LY)); I0(g, *a, **k); g.tw = np.where(np.abs(g.N[:, 0]) > .9, LY, W/2); print('  마디', g.nn, '꽉 찬 살 몫', round(float(g.skin.sum()/(g.cov > .5).sum()), 3), flush=True)
def stress(g, u, cells=None): g.u_ = u; g.fs_ = None; return np.zeros((1, 6))
def hot(g, S, nL, excl=None, R=1., only=None, si=C.S_IN, sl=C.S_LAY):
    if g.fs_ is None: g.fs_ = FS.field(g, g.u_)
    return FS.hot(g, g.u_, nL, excl, only, R=1., si=si, sl=sl, FS=g.fs_)
def save(name, h, R, extra): (C.WORK/f"lay_{NM}_{h}_{n}{SFX}{'_old' if 'old' in A else ''}.json").write_text(json.dumps(C.clean(dict(이름=name, 벽=W/2, 위아래=LY, **extra, 경우=R)), ensure_ascii=False, indent=1), encoding='utf8')
Q.Grid.__init__, Q.Grid.stress, Q.hot, L.save, L.page = init, stress, hot, save, lambda *a, **k: None
def show(k, r): print('  ', k, {a: (b['MPa'], b['안전율'], b['자리']) for a, b in r.items() if isinstance(b, dict) and 'MPa' in b}, flush=True)
L.show = show; L.vblock(h) if NM == 'vblock' else L.nose('plug', h)
