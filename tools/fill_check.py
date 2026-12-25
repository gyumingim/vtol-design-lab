"""해석 (fea_body) 이 쓴 벽·채움과 출력 설정 (make_3mf 의 수정 상자) 을 같은 자리에서 견줌. python tools/fill_check.py -> results_2m/fill_check.json. 해석이 더 차 있는 자리가 한 덩이 30 mm3 를 넘으면 실패 (종료 1).
몸통 단면을 0.5 mm 칸으로 나눠 겉에서의 깊이를 재고, 깊이 < 벽 두께 이거나 꽉 채움 구역이면 1, 아니면 채움 %. 실제 G-code 의 차 있음은 gcode_fill.py 가 봄."""
import sys, os, re, json, pathlib, datetime, numpy as np
sys.path.insert(0, 'tools'); from scipy import ndimage as ND; import manifold3d as m3
sys.stdout.reconfigure(encoding='utf-8'); S = open('tools/fea_body.py', encoding='utf-8').read(); i = S.index('def walls_v('); VAR = ''; exec(S[:S.index('\n', i)]); import make_3mf as K, make_v3 as M
h = .5; LWm = lambda n: .42+.45*(n-1); seat = seatbox
def spec(jobs):      # 몸통 조각 k 의 (기본 벽 수, 채움, 조각 높이 범위, 수정 상자)
    out = {}
    for _, (_, pl) in jobs.items():
        for _, ps in pl:
            for q in ps:
                m = re.match(r'01_몸통조각_(\d)of4', q['stl'])
                if m: out[int(m[1])] = q
    return out
def val(c, w, r): return int(c.get('wall_loops', w)), float(c.get('sparse_infill_density', f'{r*100}%').strip('%'))/100
rot = lambda k: m3.Manifold(m3.Mesh(G['geo'][k][0].astype(np.float32), G['geo'][k][1].astype(np.uint32))).rotate([0, -90, 0])      # x -> z (단면을 x 로 자름)
SP = spec(K.JOBS); V = G['geo']['body_notube'][0]; mm = rot('body_notube'); FP = {k: rot(f'fp{k}') for k in (1, 2, 3, 4)}      # 해석 = 붙은 한 덩어리의 겉에서 깊이, 출력 = 조각마다 겉에서 깊이
lo, hi = V.min(0)-2, V.max(0)+2; res = {}
import gcode_fill as GF; raster = lambda x, m=mm: GF.raster(m, x, lo, hi, h)
XS = np.arange(-69.5, 639.5, h); yy, zz = np.meshgrid(lo[1]+(np.arange(int((hi[1]-lo[1])/h))+.5)*h, lo[2]+(np.arange(int((hi[2]-lo[2])/h))+.5)*h); DIF = np.zeros((len(XS),)+yy.shape, np.float32); vol = 0.
for i, x in enumerate(XS):
    I = raster(x); q = np.stack([np.full(I.sum(), x), yy[I], zz[I]], 1)
    if not len(q): continue
    dep = (ND.distance_transform_edt(I)*h-.25)[I]; vol += len(q)*h**3; s = solid(q); a = np.where(s | (dep < LWm(walls(q))), 1., rho(q))
    b = np.full(len(q), np.nan); one = np.ones(I.shape, np.float32)*np.nan
    for k in SP:
        if not FP[k].bounding_box()[2] < x < FP[k].bounding_box()[5]: continue
        J = raster(x, FP[k])
        if not J.any(): continue
        qq = np.stack([np.full(J.sum(), x), yy[J], zz[J]], 1); e = (ND.distance_transform_edt(J)*h-.25)[J]; P3 = SP[k]; w0, r0 = val(P3['cfg'], 1, .05); w = np.full(len(qq), w0); r = np.full(len(qq), r0); bb = FP[k].bounding_box(); H = bb[5]-x if k in (1, 3) else x-bb[2]
        for z0, z1, c in P3['rng']:
            if z0 <= H < z1: W_, R_ = val(c, 1, .05); w[:] = W_; r[:] = R_
        for n, m, c in (P3['mods'][0]() if P3['mods'] else []):
            t = m.bounding_box(); j = np.all((qq >= np.array(t[:3])) & (qq <= np.array(t[3:])), 1)
            if 'wall_loops' in c: w[j] = int(c['wall_loops'])
            if 'sparse_infill_density' in c: r[j] = float(c['sparse_infill_density'].strip('%'))/100
        v = np.where((e < LWm(w)) | (r > .99), 1., r); one[J] = v; res[k] = res.get(k, 0)+v.sum()*h**3
    b = one[I]; b = np.where(np.isnan(b), 1., b)      # 이음고리 (따로 뽑는 얇은 고리, 벽 3줄) 는 속이 참
    d = a-b; d[seat(q)] = 0; DIF[i][I] = d
print('몸통 부피 mm3', round(vol), round(mm.volume())); assert abs(vol/mm.volume()-1) < .02
for nm, D_ in (('해석이 더 참 (위험)', DIF > .2), ('출력이 더 참 (안전 쪽)', DIF < -.2)):
    L, n = ND.label(D_, np.ones((3, 3, 3))); ob = ND.find_objects(L); vs = np.bincount(L.ravel())[1:]*h**3; T = []
    for j in np.argsort(-vs)[:40]:
        if vs[j] < 30: break
        o_ = ob[j]
        if o_[0].stop-o_[0].start < 3: continue      # 구역 경계의 반올림 (두께 1 mm 까지)
        T.append(dict(mm3=round(float(vs[j])), 차이=round(float(DIF[o_][L[o_] == j+1].mean()), 2), x=[float(XS[o_[0].start]), float(XS[o_[0].stop-1])], y=[round(float(lo[1]+o_[2].start*h), 1), round(float(lo[1]+o_[2].stop*h), 1)], z=[round(float(lo[2]+o_[1].start*h), 1), round(float(lo[2]+o_[1].stop*h), 1)]))
    res[nm] = T; print(nm, len(T), '덩이'); [print('  ', t) for t in T]
print('조각별 PLA g (출력 설정 추정)', {k: round(float(v*.00124), 1) for k, v in res.items() if isinstance(k, int)})
json.dump(dict(만든시각=datetime.datetime.now().isoformat(timespec='minutes'), 조각별_g={k: round(float(v*.00124), 1) for k, v in res.items() if isinstance(k, int)}, **{k: v for k, v in res.items() if isinstance(k, str)}), open('results_2m/fill_check.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1); sys.exit(bool(res['해석이 더 참 (위험)']))
