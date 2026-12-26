"""12-25 V 꼬리 가운데 블록·코 플러그를 G-code 에서 잰 실제 껍질로 다시 풂 (전에는 위아래 껍질을 벽 두께만큼 참으로 둠).
V 블록: PLA 벽 3줄 1.32, 위아래 2겹 0.4, 채움 15 %, 층 = x. 코 플러그: PETG 벽 5줄 2.22, 위아래 6겹 1.2, 채움 40 %, 층 = x. 읽기 = fea_surf (겉면, 1 mm 평균).
python tools/fea_lay_local.py vblock|plug h=1.5 [nw=12] [old] -> FEA_WORK/lay_<이름>_<h>_<n>.json. 계산값, 실물 시험 전."""
import sys, os, json; A = sys.argv[1:]; o = {a.split('=')[0]: a.split('=')[1] for a in A if '=' in a}; NM = A[0]; h = float(o.get('h', 2)); n = int(o.get('nw', round(h/.5))); sys.argv = ['x']
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, fea_local as L
I0, S0 = Q.Grid.__init__, Q.Grid.stress; W, LY = dict(vblock=(2.64, .4), plug=(4.44, 1.2))[NM]; LY = float(o.get('ly', LY)); W = float(o.get('w', W)); RH = o.get('rho'); SFX = ''.join(f'_{k}{o[k]}' for k in ('ly', 'w', 'rho', 'rh', 'th') if k in o)+('_cut' if 'cut' in A else '')      # ly, w, rho = 고침 견줌
def init(g, *a, **k): k.update(n=k.pop('nn', n), walls=W, **(dict(rho=float(RH)) if RH else {})); 'old' in A or k.update(lay=(0, LY)); I0(g, *a, **k); g.tw = np.where(np.abs(g.N[:, 0]) > .9, LY, W/2); print('  마디', g.nn, '꽉 찬 살 몫', round(float(g.skin.sum()/(g.cov > .5).sum()), 3), flush=True)
def stress(g, u, cells=None): g.u_ = u; g.fs_ = None; return np.zeros((1, 6))
def hot(g, S, nL, excl=None, R=1., only=None, si=C.S_IN, sl=C.S_LAY):
    if g.fs_ is None: g.fs_ = FS.field(g, g.u_)
    if 'pl' in o and not getattr(g, 'pl_', None) is g.u_:      # 겉면은 바깥에서 미는 힘이 없음 → 면 안 성분만 (skin_read). 힘을 준 관·핀 구멍 면은 그대로. 읽기 두 가지를 같이 찍음
        import skin_read as SR; k, S = g.fs_; t = np.minimum(FS.thick(g)[k], FS.solidto(g)[k]); P_ = g.P[k]; ld = LOADED(P_); q = ~ld & (t <= 1.7); S2 = S.copy(); S2[q] = SR.proj(S[q], g.N[k][q]); q0 = ~ld & ~q; S2[q0, :1] = SR.proj(S[q0, :1], g.N[k][q0]); g.pl_ = g.u_; print('   면 안 읽기', {a_: (v['MPa'], v['안전율'], '깊이', v['깊이'], v['자리']) for a_, v in FS.hot(g, g.u_, nL, excl, only, R=1., si=si, sl=sl, FS=(k, S2)).items()}, '얇은 점 몫', round(float(q.mean()), 2), flush=True)
    return FS.hot(g, g.u_, nL, excl, only, R=1., si=si, sl=sl, FS=g.fs_)
def save(name, h, R, extra): (C.WORK/f"lay_{NM}_{h}_{n}{SFX}{'_old' if 'old' in A else ''}.json").write_text(json.dumps(C.clean(dict(이름=name, 벽=W/2, 위아래=LY, **extra, 경우=R)), ensure_ascii=False, indent=1), encoding='utf8')
Q.Grid.__init__, Q.Grid.stress, Q.hot, L.save, L.page = init, stress, hot, save, lambda *a, **k: None
def show(k, r): print('  ', k, {a: (b['MPa'], b['안전율'], b['자리']) for a, b in r.items() if isinstance(b, dict) and 'MPa' in b}, flush=True)
def vcut(h):
    """V 블록의 센 쪽 (왼쪽 귀, 판 관 구멍 옆 얇은 살) 만 잘라 잔 칸으로: x 868~935, y < 3. 자른 두 면을 붙잡음 (블록 가운데가 훨씬 굵음). 힘은 vblock 과 같은 것, 왼쪽만. rh = 판 관 구멍 반지름 (지금 5.2, 줄이면 살이 두꺼워짐)."""
    import manifold3d as m3, math; P, VT = L.P, L.P['VT']; ZT = VT['ZT']; gm = math.radians(VT['G']); s = -1; xr = P['rodx'][1]; e = np.array([0, s*math.cos(gm), math.sin(gm)]); O = np.array([xr, 0, ZT]); rh = float(o.get('rh', 5.2)); xc, yc = float(o.get('xc', 868)), float(o.get('yc', 3))
    m = m3.Manifold(m3.Mesh(np.asarray(L.GE['vblock'][0], np.float32), np.asarray(L.GE['vblock'][1], np.uint32))); v0 = m.volume()
    if rh < 5.2:
        import make_v3 as M; a_, b_ = tuple(O+e*8), tuple(O+e*39.99); m = m+((M.cyl(a_, b_, 10.6)-M.cyl(tuple(O+e*7), tuple(O+e*41), 2*rh)) ^ m3.Manifold.hull(m)); print('  더한 살 mm3 (한쪽)', round(m.volume()-v0))
    if 'th' in o:      # 구멍 옆 얇은 살 (약 1.7 mm) 바깥에 살 더하기: 구멍 둘레 반지름 5.2 + 1.7 + th 인 통 (구멍은 그대로)
        import make_v3 as M; w0, w1 = (float(v) for v in o.get('tw', '27:39.99').split(':')); full = m; m = m+(M.cyl(tuple(O+e*w0), tuple(O+e*w1), 2*(6.9+float(o['th'])))-M.cyl(tuple(O+e*7), tuple(O+e*41), 10.4)); print('  더한 살 mm3 (한쪽)', round(m.volume()-v0, 1), '상자', np.round(m.bounding_box(), 1), np.round(full.bounding_box(), 1))
    LV = __import__('pickle').load(open(C.WORK/'land_v.pkl', 'rb')) if (C.WORK/'land_v.pkl').exists() else {}; c0 = L.cut; L.cut = lambda c, pr, x: (LV[c][1], LV[c][2]) if c in LV else c0(c, pr, x)
    if LV: L.CASES = [c for c in L.CASES if 'V 꼬리' in c or c == '네 발 15.6 g + 뒤로 끌림 0.4 + 짐']+list(LV)
    q = (m ^ m3.Manifold.cube([200, 100, 200]).translate([xc, yc-100, 0])).to_mesh(); g = Q.Grid(np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts), h=h, walls=3, rho=.15, name='V 블록 왼쪽 귀'); global LOADED; LOADED = lambda p: (np.linalg.norm((p-O)-((p-O)@e)[:, None]*e, axis=1) < rh+.6) | (np.linalg.norm((p-O-np.array([P['XL']+VT['pin'][2]-xr, 0, 0]))-((p-O)@e)[:, None]*e, axis=1) < 2.8); SL = o.get('sol')
    if SL:      # sol = 반지름:처음:끝[,...] (판 길이 방향) : 관 구멍 둘레만 꽉 채우는 수정자 볼륨
        SS = [tuple(map(float, q_.split(':'))) for q_ in SL.split(',')]; near = lambda x: np.any([(np.linalg.norm((x-O)-((x-O)@e)[..., None]*e, axis=-1) < sr) & ((x-O)@e > s0) & ((x-O)@e < s1) for sr, s0, s1 in SS], 0); ks = near(g.pts()) & (g.cov > .3); g.Ee[ks] = g.E*g.cov[ks]; g.skin[ks] = True; g.tw = np.where(near(g.P-.3*g.N), 99., g.tw)
    k = (np.abs(g.P[:, 1]-yc) < .02) | (np.abs(g.P[:, 0]-xc) < .02); g.spring(g.P[k], 3e3*g.W[k]); g.solve_setup(); FF = []; BO = {}
    MF = float(o.get('mf', 1.)); nv = np.array([0, math.sin(gm), math.cos(gm)]); w_ = (g.P-O)@e; fc_ = (np.abs(w_-VT['sJ']) < .3) & (g.N@e > .7); us, ws = P['XL']+VT['scr'][0], VT['sJ']+VT['scr'][1]; d_ = g.P-O-e*ws; d_[:, 0] -= us-xr; hol = (np.abs(np.hypot(d_[:, 0], d_@e)-2.) < .35) & (np.abs(d_@nv) < 3.3) & (d_@e > .5)      # mf = 앞뒤 휨 가운데 관 구멍이 나르는 몫. 나머지 = 판 뿌리 면이 블록 면을 누르고 (끝 10 mm) 혀의 M3 가 당기는 짝힘 (관은 구멍에서 0.2 mm 놀아 이 길이 먼저 섬). 반대쪽 (앞 끝을 누르는 쪽) 은 나사가 바로 그 자리라 팔이 없어 구멍이 다 나름
    for c in L.CASES:
        g.rec = []; cm = O+e*23; F_, M_ = L.cut(c, lambda k, r: k[0] == 'v' and k[1] == s, cm); mb = max(float(M_@nv), 0)*(1-MF); M_ = M_-mb*nv; fx = 0
        if abs(mb) > 1: x_ = g.P[:, 0]; pn = fc_ & ((x_ > VT['xB1']-10) if mb > 0 else (x_ < x_[fc_].min()+10)); HO = hol.sum() > 4; assert (HO or us < xc) and pn.sum() > 10, (hol.sum(), pn.sum(), us)      # 혀 나사가 자른 상자 밖이면 그 당김은 자른 면이 받는 것으로; xm = np.average(x_[pn], weights=g.W[pn]); C_ = abs(mb)/abs(xm-us); fx = g.fpoint(g.P[pn], -e[None]*C_*g.W[pn][:, None]/g.W[pn].sum())+(g.fpoint(g.P[hol], e[None]*C_*g.W[hol][:, None]/g.W[hol].sum()) if HO else 0); print('  짝힘 N', round(C_), '팔 mm', round(xm-us, 1), c, flush=True)
        a, _ = g.tube(e, O, rh, 6, 40, F_, M_); Tw = M_@e; xp = P['XL']+VT['pin'][2]; op = np.array([xp, 0, ZT]); n = np.cross(e, [1., 0, 0]); f = a
        if xp > xc: q_ = Tw/(xp-xr)/((np.cross([1., 0, 0], n))@e); f = f+g.tube(e, op, 2.15, 26, 40, q_*n, np.zeros(3))[0]+g.tube(e, O, rh, 6, 40, -q_*n, np.zeros(3))[0]
        else: f = f+g.tube(e, O, rh, 6, 40, -Tw/(xp-xr)/((np.cross([1., 0, 0], n))@e)*n, np.zeros(3))[0]
        FF.append(f+fx); BO[c] = (np.concatenate([a_ for a_, _ in g.rec]), np.concatenate([b_ for _, b_ in g.rec])); g.rec = None; dF = np.abs(BO[c][1].sum(0)-FF[-1].sum(0)).max(); assert dF < 1e-3, dF
    U = g.solve(np.array(FF)); R = {}; ex = lambda x: (x[:, 1] > yc-8) | (x[:, 0] < xc+6)
    if 'sub' in o:      # sub = x0:x1:칸:잔칸 (앞뒤로만 더 자름, 구멍 길이는 다 들어감): 자른 면을 붙잡지 않고 위 풀이의 변위로 끎. 12-26: 구멍을 자른 상자 (yc -14) 는 bore 가 같은 모멘트를 짧은 길이에 몰아 틀렸음
        x0, x1, hf, nf = (float(v) for v in o['sub'].split(':')); q = (m ^ m3.Manifold.cube([x1-x0, 100, 200]).translate([x0, yc-100, 0])).to_mesh(); f = Q.Grid.__new__(Q.Grid); init(f, np.asarray(q.vert_properties)[:, :3].astype(float), np.asarray(q.tri_verts), h=hf, walls=3, rho=.15, name='V 블록 잔 칸', nn=int(nf))
        if SL: ks = near(f.pts()) & (f.cov > .3); f.Ee[ks] = f.E*f.cov[ks]; f.skin[ks] = True; f.tw = np.where(near(f.P-.3*f.N), 99., f.tw)
        on = (np.abs(f.P[:, 1]-yc) < .02) | (np.abs(f.P[:, 0]-x0) < .02) | (np.abs(f.P[:, 0]-x1) < .02); pt = f.P[on]; kw = 3e4*f.W[on]; ci, s_ = g.locate(pt); N_ = Q.shp(s_)[0]; f.spring(pt, kw); BL = []
        for c in L.CASES: p9, f9 = BO[c]; k9_ = (p9[:, 0] > x0) & (p9[:, 0] < x1); w9 = f.fpoint(p9[k9_], f9[k9_]); s9 = np.abs(f9[k9_]).sum()+1e-9; m9 = p9[k9_].mean(0) if k9_.any() else 0; X9 = np.zeros((f.nn, 3)); X9[f.con.ravel()] = (f.cx[:, None]+Q.ND[None]*f.h/2).reshape(-1, 3); e9 = np.abs(w9.sum(0)-f9[k9_].sum(0)).max()/s9, np.abs(np.cross(X9-m9, w9).sum(0)-np.cross(p9[k9_]-m9, f9[k9_]).sum(0)).max()/(s9*10); print('    상자 안 힘 넘김', c, '점', int(k9_.sum()), '/', len(p9), '합 N', f9[k9_].sum(0).round(1).tolist(), '오차', np.round(e9, 5).tolist()); assert max(e9) < .01, '상자에 넣은 힘이 큰 칸과 다름'
        for c, u in zip(L.CASES, U): BL.append(f.fpoint(pt, np.einsum('ma,max->mx', N_, u[g.con[ci]])*kw[:, None])+f.fpoint(BO[c][0][(k_ := (BO[c][0][:, 0] > x0) & (BO[c][0][:, 0] < x1))], BO[c][1][k_]))      # 12-26: 큰 칸에 넣은 점마다의 힘 가운데 상자 안의 것만 (나머지는 자른 면 변위가 전함). 전에는 구멍이 잘린 상자에 관 힘을 통째로 다시 맞춰 넣어 틀렸음 (x0 904 가 구멍 x 899.8~910.2 를 자름)
        ex = lambda x: (x[:, 1] > yc-5) | (x[:, 0] < x0+3) | (x[:, 0] > x1-3); g.S.free() if hasattr(g.S, 'free') else None; f.solve_setup(); U = f.solve(np.array(BL)); g = f
    for c, u in zip(L.CASES, U):
        S = g.stress(u); R[c] = Q.hot(g, S, (1, 0, 0), ex); show(c, R[c]); k9, S9 = g.fs_; P9 = g.P[k9]
        for a_ in ('층 사이', '층 사이 (전단 11.4)'): j9 = np.linalg.norm(P9-np.array(R[c][a_]['자리']), axis=1) < 1.; T9 = np.average(S9[j9, 0], axis=0, weights=g.W[k9][j9]); print('      성분 (1 mm 평균, 겉)', a_, dict(층사이당김_xx=round(float(T9[0]), 1), 층사이전단=round(float(np.hypot(T9[4], T9[5])), 1), 층안_yy_zz_yz=T9[[1, 2, 3]].round(1).tolist()), flush=True)
    save('V 블록 왼쪽 귀만', h, R, {})
L.show = show; vcut(h) if 'cut' in A else L.vblock(h) if NM == 'vblock' else L.nose('plug', h)
