"""겉면 응력 읽기 (12-25 독립 점검 뒤): 두께 방향으로 평균하지 않음. fea_grid.hot 은 반지름 2 mm 공 평균이라 얇은 벽의 휨이 앞뒤로 지워졌음.
겉면 점마다 안쪽으로 벽 두께 속 의 응력을 변위장에서 바로 셈하고, 막 (가운데 값) + 휨 (겉면 값 - 가운데 값) 으로 가름. 평균은 같은 깊이, 같은 쪽을 보는 점끼리 면 안 반지름 R 만.
칸 속 잔 칸 (d) 이 벽을 번지게 해서 휨 강성이 실제보다 큼 → 벽 휨을 k = 1 + K (d/t)^2 배로 되돌림 (K = 4.6, 칸 안을 12로 나누면 2.5. 자유 판 시험에 맞춘 식. 힘으로 휘는 벽 기준이라 나쁜 쪽)."""
import fea_core as C, fea_grid as Q, numpy as np
KD = lambda n: 4.6 if n <= 6 else 2.5; DEP = np.linspace(0, 1, 3)
S_SH = 11.4      # 층 사이 전단 세기 MPa (Reverte 2020, ASTM D2344, 눕힌 시편. 논문 범위 11.4~22.1 의 아래쪽)
def lay2(S, nL):      # 층 사이 당김과 전단을 제곱합으로: sqrt((당김/20)^2 + (전단/11.4)^2) x 20 MPa. 누름은 0 으로 (마찰 도움은 안 봄)
    n = np.asarray(nL, float); n = n/np.linalg.norm(n); t = np.stack([S[..., 0]*n[0]+S[..., 5]*n[1]+S[..., 4]*n[2], S[..., 5]*n[0]+S[..., 1]*n[1]+S[..., 3]*n[2], S[..., 4]*n[0]+S[..., 3]*n[1]+S[..., 2]*n[2]], -1); sn = t@n; tau2 = np.clip((t**2).sum(-1)-sn**2, 0, None); return np.sqrt(np.clip(sn, 0, None)**2+tau2*(C.S_LAY/S_SH)**2)
def meas(S, nL): return (*C.measure(S, nL), lay2(S, nL))
def thick(g, cap=6.):      # 겉면 점마다 살 두께 (반대쪽 겉면까지) mm
    if getattr(g, 'T_', None) is None:
        T = np.full(len(g.P), cap); tr = C.cKDTree(g.P); st = np.arange(.3, cap+.01, .15)
        for d in st[::-1]:
            dd, i = tr.query(g.P-g.N*d, workers=2, distance_upper_bound=.7); k = np.isfinite(dd); i = np.where(k, i, 0); z = np.einsum('ij,ij->i', g.P-g.P[i], g.N); k &= (np.einsum('ij,ij->i', g.N[i], g.N) < -.6) & (np.abs(z-d) < .15); T[k] = z[k]
        g.T_ = T
    return g.T_
FILL, REACH = .35, 1.      # 0.2 → 0.35 (12-25: 덧댐 턱 끝 칸의 살이 22 % 라 0.41 로 읽힘, 0.35 면 1.6 = 0.5 mm 답. 다른 자리 값은 그대로). 살이 이만큼 (칸 부피 몫) 못 찬 칸의 변위는 안 믿음 / 옆 칸을 늘려 읽는 거리 한도 (칸 크기의 몇 배). 더 멀면 안 옮기고 원래 칸에서 읽음 (얇은 벽만 지나는 칸이 두꺼운 이웃 값으로 바뀌지 않게)
OFF = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if (a, b, c) != (0, 0, 0)])
def place(g, p):      # locate 와 같되, 살이 거의 없는 칸 (모서리가 살짝 걸친 칸) 의 점은 바로 옆 찬 칸의 변위 식을 그 점까지 늘려서 읽음 (가까운 점만). 그런 칸은 힘을 못 받는 마디가 헛돌아 가짜 큰 응력이 나옴 (12-25 붐 허브: 칸 1.5 에서 한 점 162 MPa, 칸 0.5 로 풀면 2 MPa)
    i, s = g.locate(p)
    if not hasattr(g, 'cov') or not hasattr(g, 'cell'): return i, s
    if getattr(g, 'fl_', None) is None: g.fl_ = np.asarray(g.cov).reshape(len(g.cell), -1).mean(1)
    b = np.where(g.fl_[i] < FILL)[0]
    if len(b):
        c = g.cell[i[b]][:, None]+OFF[None]; ok = ((c >= 0) & (c < g.D)).all(-1); k = np.ravel_multi_index(np.clip(c, 0, np.asarray(g.D)-1).reshape(-1, 3).T, g.D); j = np.minimum(np.searchsorted(g.ck, k), len(g.ck)-1); ok &= (g.ck[j] == k).reshape(ok.shape); j = j.reshape(ok.shape); ok &= g.fl_[j] >= FILL
        q = (p[b][:, None]-g.cx[j])*2/g.h; d = np.where(ok, np.linalg.norm(q-np.clip(q, -1, 1), axis=-1), np.inf); m = d.argmin(1); r = np.arange(len(b)); f = d[r, m] <= 2*REACH; i, s = i.copy(), s.copy(); i[b[f]] = j[r, m][f]; s[b[f]] = np.clip(q[r, m][f], -1.6, 1.6)
    return i, s
def at(g, u, p):      # 점의 응력 (m, 6), 살이 꽉 찬 PLA 로
    o = np.empty((len(p), 6), np.float32)
    for a in range(0, len(p), 40000): i, s = place(g, p[a:a+40000]); o[a:a+40000] = np.einsum('sai,si->sa', Q._B(Q.shp(s)[1]*2/g.h), u[g.con[i]].reshape(len(i), 60), optimize=True)@C.C0.T*g.E
    return o
def mat(g, p):      # 점이 든 잔 칸이 벽 (강성이 PLA 의 반 넘음) 인가. 칸이 아예 없는 곳 (부품 밖) 은 거짓. 읽기용 격자 (Light) 는 칸이 있는지만 봄
    i, s = g.locate(p); far = np.abs(p-g.cx[i]).max(1) > g.h/2*1.001
    if not hasattr(g, 'Ee'): return (~far).astype(float)
    q = np.clip(((s+1)/2*g.n).astype(int), 0, g.n-1); return (g.Ee[i, np.ravel_multi_index(q.T, (g.n,)*3)] > .5*g.E).astype(float)*~far
def solidto(g, cap=6.):      # 겉면 점에서 안쪽으로 꽉 찬 재료가 이어지는 두께 (cap = 6 까지. 12-25 독립 검사: 2.4 에서 멈추고 6 으로 두어 두꺼운 살의 깊은 점이 부품 밖에서 읽혔음 = 가짜 큰 값). 껍질 줄 수가 아니라 실제 칸 재료로: 모서리처럼 옆 벽이 받치는 곳은 얇은 껍질이 아님
    if getattr(g, 'tm_', None) is None:
        t = np.full(len(g.P), 6.); live = np.arange(len(g.P))
        for d in np.arange(g.d/2, cap, g.d/2):
            m = mat(g, g.P[live]-g.N[live]*d) > 0; t[live[~m]] = d if d > g.d*1.1 else 0; live = live[m]
        g.tm_ = np.where(t > 0, t, np.minimum(g.tw, 6.))
    return g.tm_
def reach(g, cap=6.):      # 읽기용 격자 (Light): 안쪽으로 칸이 이어지는 깊이
    if getattr(g, 're_', None) is None:
        t = np.full(len(g.P), cap); live = np.arange(len(g.P))
        for d in np.arange(.25, cap+.01, .25): m = mat(g, g.P[live]-g.N[live]*d) > 0; t[live[~m]] = max(d-.25, .2); live = live[m]
        g.re_ = t
    return g.re_
WMIN = .1
def sliver(g):      # 폭 0.1 mm 도 안 되는 실금 면 (도형을 더하고 뺄 때 남는, 뽑으면 없는 면) 의 점: 같은 쪽을 보는 넓이가 둘레 0.5 mm 안에 거의 없음. 이런 면은 법선이 벽과 엉뚱해서 '두께 방향' 이 벽을 따라 옆으로 나가 턱 모서리까지 감 = 가짜 큰 값 (12-25: 덧댐 턱에서 0.33, 0.5 mm 칸으로 풀면 1.6)
    if getattr(g, 'sl_', None) is None:
        q = np.c_[np.floor(g.P/.1), np.rint(g.N*6)].astype(np.int32); q -= q.min(0); j = np.ravel_multi_index(q.T, q.max(0)+1); _, i0, j = np.unique(j, return_index=True, return_inverse=True); j = j.ravel(); w = np.bincount(j, g.W); p = np.stack([np.bincount(j, g.P[:, c]*g.W) for c in range(3)], 1)/w[:, None]; n = g.N[i0]; tr = C.cKDTree(p); o = np.zeros(len(p), bool)      # 0.1 mm 안 같은 쪽 점은 하나로 (점이 빽빽한 곳에서도 넓이를 다 셈)
        for a in range(0, len(p), 100000):
            s = slice(a, a+100000); d, i = tr.query(p[s], k=200, distance_upper_bound=.5, workers=2); ok = np.isfinite(d); i = np.where(ok, i, 0); A = np.where(ok & (np.einsum('mkx,mx->mk', n[i], n[s]) > .9), w[i], 0).sum(1); o[s] = A/np.where(ok.all(1), d[:, -1], .5)*.5 < WMIN      # 200개로 모자라면 닿은 반지름으로 고침
        g.sl_ = o[j]
    return g.sl_
def field(g, u, sel=None, fix=True):      # -> 점 번호, 응력 (점, 깊이 3 = 겉, 가운데, 안쪽 면, 6)
    k = (np.arange(len(g.P)) if len(g.P) < 6e5 else np.where(np.random.default_rng(1).random(len(g.P)) < np.clip(6*g.W, .02, 1))[0]) if sel is None else np.where(sel)[0]; k = k[~sliver(g)[k]]; T = thick(g)[k]; tw = g.tw[k]; t = np.minimum(T, solidto(g)[k]) if hasattr(g, 'Ee') else np.where(T < 2*tw, T, np.minimum(np.minimum(tw, 6.), reach(g)[k])); t = np.maximum(t, .2); e = np.minimum(.02, t*.05)
    if hasattr(g, 'Ee'):      # 벽 재료가 없는 점 (칼날처럼 얇은 모서리, 잔 칸이 못 담은 얇은 벽) 은 못 읽음 → 빼고 넓이를 남김 (12-25 점검: 재는 점이 0개인 벽을 놓치지 않게). read_check 가 봄
        q = np.max([mat(g, g.P[k]-g.N[k]*(np.minimum(t, 1.)*z)[:, None]) for z in (.15, .35, .5, .65, .85)], 0) > 0; g.unread = k[~q]; k, T, tw, t, e = k[q], T[q], tw[q], t[q], e[q]
    ZF = np.array([.1, .3, .5, .7, .9]); thin = t <= 2; S = np.empty((len(k), 3, 6), np.float32)
    if (~thin).any(): q = ~thin; S[q] = np.stack([at(g, u, g.P[k][q]-g.N[k][q]*(e+(t-2*e)*z)[q][:, None]) for z in DEP], 1)
    if thin.any():      # 얇은 벽: 벽 속 다섯 깊이에 직선을 맞춰 두 겉면 값. 속채움으로 나간 점 (그 잔 칸의 강성이 PLA 의 반 밑) 은 뺌: 약한 칸의 변형은 벽의 응력이 아님
        q = thin; p = [g.P[k][q]-g.N[k][q]*(t[q]*z)[:, None] for z in ZF]; Y = np.stack([at(g, u, x) for x in p], 1); v = np.stack([mat(g, x) for x in p], 1); v[v.sum(1) == 0, 1] = 1; sw = v.sum(1); zm = v@ZF/sw; ym = np.einsum('nz,nza->na', v, Y)/sw[:, None]; dz = ZF[None]-zm[:, None]; vz = (v*dz**2).sum(1); sl = np.where(vz[:, None] > .02, np.einsum('nz,nza->na', v*dz, Y)/np.maximum(vz, 1e-9)[:, None], 0); S[q] = np.stack([ym+sl*(z-zm)[:, None] for z in DEP], 1)
    if getattr(g, 'tw_real', None) is not None: r = np.where(T >= 2*tw, np.minimum(tw, 6.)/np.minimum(g.tw_real[k], 6.), 1.)[:, None, None]; m = S[:, 1:2]; S = m*r+(S-m)*r*r      # 모델 벽이 실제보다 두꺼웠던 옛 풀이: 같은 힘이면 막 1/t, 휨 1/t^2
    if fix: m = S[:, 1:2]; q = np.minimum(1+KD(g.n)*(g.d/t)**2, 4.); q = q if hasattr(g, 'Ee') else np.where((tw < .45) & (T >= 2*tw), 1., q); S = m+(S-m)*q[:, None, None]      # 읽기용 격자는 0.4 mm 껍질 뒤가 벽인지 속채움인지 몰라 키우지 않음
    return k, S
FREE = .6      # 자유 겉면의 힘 (응력 x 법선, 진짜는 0) 이 읽은 응력의 이 몫을 넘으면 '의심' (12-25: 칸보다 좁은 틈을 한 칸이 이어 붙여 0 이어야 할 자리에 55 MPa 가 읽혔음). 시험 (fea_surf_step.py) 의 멀쩡한 오목 모서리는 0.52 까지, 가짜는 1 안팎. 표시만 하고 지우지 않음 → 칸 0.5 로 다시. 힘이 닿는 면 (나사 머리, 받침, 접착) 도 표시될 수 있음
def trac(S, N):      # 겉면 힘 크기 / 주응력 크기 (가장 큰 절댓값), 점마다. S (.., 6), N (.., 3)
    T = np.empty(S.shape[:-1]+(3, 3)); 
    for q, (i, j) in enumerate(C.VOI): T[..., i, j] = T[..., j, i] = S[..., q]
    t = np.linalg.norm(np.einsum('...ij,...j->...i', T, N), axis=-1); return t, t/np.maximum(np.abs(np.linalg.eigvalsh(T)).max(-1), 1e-6)
def hot(g, u, nL, excl=None, only=None, R=1., si=C.S_IN, sl=C.S_LAY, fix=True, FS=None):
    """-> {'층 안': ..., '층 사이': ...} (fea_grid.hot 과 같은 모양). R = 면 안 평균 반지름 mm. FS = field 결과를 돌려쓸 때."""
    k, S = FS or field(g, u, None, fix); k0, S0 = k, S; pre = np.ones(len(k), bool)
    if only is not None: pre = only(g.P[k])      # 고른 자리 + 둘레 R 만 (평균에는 둘레 점도 들어감)
    if not len(k) or not pre.any(): return {}
    if only is not None and pre.mean() < .7: q = C.cKDTree(g.P[k][pre]).query(g.P[k], distance_upper_bound=R)[0]; q = np.isfinite(q); k, S, pre = k[q], S[q], pre[q]
    ok = pre if excl is None else pre & ~excl(g.P[k])
    if not ok.any(): return {}
    P, N, w = g.P[k], g.N[k], g.W[k]; w = w/np.clip(6*w, .02, 1) if len(g.P) >= 6e5 else w; tr = C.cKDTree(P); o = {}; a, b, c2 = meas(S, nL); f_ = lambda x: round(float(x), 2)
    def avg(i, z):      # 점 i, 깊이 z 의 면 안 평균 텐서
        A = np.empty((len(i), 6))
        for a_ in range(0, len(i), 5000):
            I, Z = i[a_:a_+5000], z[a_:a_+5000]; nb = tr.query_ball_point(P[I], R, workers=2, return_length=False); ln = np.array([len(l) for l in nb]); fl = np.concatenate(nb).astype(int); ow = np.repeat(np.arange(len(I)), ln); q = np.einsum('ij,ij->i', N[fl], N[I][ow]) > .9; fl, ow = fl[q], ow[q]; ww = w[fl]; T_ = S[fl, Z[ow]]*ww[:, None]; sw = np.bincount(ow, ww, len(I))
            for c_ in range(6): A[a_:a_+5000, c_] = np.bincount(ow, T_[:, c_], len(I))/sw
        return A
    for j, (nm, v, lim) in enumerate((('층 안', a, si), ('층 사이', b, sl), ('층 사이 (전단 11.4)', c2, sl))):
        # 빠짐없이: 주응력 값은 볼록함수라 '평균의 값 <= 둘레 점들의 가장 큰 값'. 그래서 한 점 값이 지금 최고보다 큰 점들의 둘레 R 안만 다 보면 온 겉면을 본 것과 같음 (12-25 GPU 담당 지적: 전에는 5개마다 하나만 봤음)
        best = (-1.,); nd = v.shape[1]; done = np.zeros(v.shape, bool); done[~ok] = True; near = np.where(ok[:, None], v, -1.)
        if excl is not None or only is not None: vv = v      # 둘레 점은 뺀 자리에 있어도 씨앗이 됨
        else: vv = near
        od = np.argsort(-vv.ravel()); a0 = 0; m0 = 200
        while a0 < len(od) and vv.ravel()[od[a0]] > best[0]:
            sd = od[a0:a0+m0]; sd = sd[vv.ravel()[sd] > best[0]]; a0 += m0; m0 = min(m0*2, 20000); si_, sz = np.unravel_index(sd, v.shape); c = []
            for z in np.unique(sz):
                q = np.unique(np.concatenate([np.asarray(l) for l in tr.query_ball_point(P[si_[sz == z]], R, workers=2)]).astype(int)); q = q[~done[q, z]]; done[q, z] = True; c.append((q, np.full(len(q), z)))
            i = np.concatenate([x for x, _ in c]); z = np.concatenate([x for _, x in c])
            if len(i) == 0: continue
            A = avg(i, z); m = meas(A, nL)[j]; q = int(m.argmax())
            if m[q] > best[0]: best = (float(m[q]), int(i[q]), int(z[q]))
        m_, i_, z_ = best; M_ = avg(np.array([i_]), np.array([1])); t_, r_ = trac(avg(np.array([i_]), np.array([0])), N[[i_]]); o[nm] = dict(겉면힘MPa=f_(t_[0]), 겉면힘몫=f_(r_[0]), 의심=bool(t_[0] > FREE*m_), MPa=f_(m_), 안전율=f_(lim/max(m_, 1e-6)), 자리=P[i_].round(1).tolist(), 깊이=float(DEP[z_]), 막MPa=f_(meas(M_, nL)[j][0]), 한점꼭대기MPa=f_(near.max()), 본점=int(done.sum()-(~ok).sum()*nd))
    return o
def read_check(g, excl=None, step=10., big=20.):      # 못 읽은 겉면이 10 mm 상자 하나에 20 mm2 넘게 모인 곳 = 응력을 못 본 벽. 있으면 칸 안을 더 잘게 나눠 다시 풀어야 함
    if getattr(g, '_pc', None) is None and hasattr(g, 'cov'): g._pc = place_check(g, excl); print('   거의 빈 칸에서 읽은 겉면:', g._pc)
    if getattr(g, 'sl_', None) is not None and not hasattr(g, '_sp'): g._sp = round(float(g.W[g.sl_].sum()), 2); print('   뺀 실금 면: 점', int(g.sl_.sum()), '넓이 mm2', g._sp, '/', round(float(g.W.sum())), '| 큰 것', [g.P[j].round(1).tolist() for j in np.where(g.sl_)[0][np.argsort(-g.W[g.sl_])[:5]]])
    k = g.unread; k = k[~excl(g.P[k])] if excl is not None and len(k) else k
    if len(k) == 0: return []
    u, i = np.unique(np.floor(g.P[k]/step).astype(int), axis=0, return_inverse=True); A = np.bincount(i.ravel(), g.W[k]); return [((u[j]+.5)*step).tolist()+[round(float(A[j]))] for j in np.argsort(-A) if A[j] > big]
def place_check(g, excl=None, top=6):      # 거의 빈 칸에 든 겉면 점: 옆 칸으로 옮긴 넓이 mm2, 못 옮긴 넓이와 그 자리 (10 mm 상자, 큰 것부터). 못 옮긴 곳의 값은 그대로 읽으므로 가짜로 높을 수는 있어도 놓치지는 않음
    P = g.P-.1*g.N; i0, i1 = [np.concatenate([f_(P[a_:a_+500000])[0] for a_ in range(0, len(P), 500000)]) for f_ in (g.locate, lambda x: place(g, x))]; bad = g.fl_[i0] < FILL; mv = bad & (i0 != i1); st = bad & ~mv; k = st if excl is None else st & ~excl(g.P); u, v = np.unique(np.floor(g.P[k]/10).astype(int), axis=0, return_inverse=True) if k.any() else (np.zeros((0, 3), int), np.zeros(0, int)); A = np.bincount(v.ravel(), g.W[k], minlength=len(u)); mu, mj = np.unique(np.floor(g.P[mv]/10).astype(int), axis=0, return_inverse=True) if mv.any() else (np.zeros((0, 3), int), np.zeros(0, int)); B = np.bincount(mj.ravel(), g.W[mv], minlength=len(mu)); f = lambda u, A: [((u[j]+.5)*10).tolist()+[round(float(A[j]), 1)] for j in np.argsort(-A)[:top]]
    return dict(옮긴넓이mm2=round(float(g.W[mv].sum()), 1), 옮긴칸=int(len(np.unique(i0[mv]))), 옮긴자리=f(mu, B), 못옮긴넓이mm2=round(float(g.W[st].sum()), 1), 못옮긴칸=int(len(np.unique(i0[st]))), 못옮긴자리=f(u, A), 온넓이mm2=round(float(g.W.sum())))
def bond(g, u, P, N, W, sel, nrm, R=1., lim=C.S_BOND, u6=None):
    """접착 면. P, N, W = 이음선 둘레 겉면 점 (sel 로 고름), nrm = 맞댄 면 법선: 벽 두께 방향은 막 + 휨, 이음선을 따라서만 반지름 R 평균 → 당김 + 전단 주값"""
    k, S = field(g, u, sel); n = np.asarray(nrm, float); T = np.empty(S.shape[:-1]+(3, 3), S.dtype)
    for q, (i, j) in enumerate(C.VOI): T[..., i, j] = T[..., j, i] = S[..., q]
    t = T@n; P, N, W = g.P[k], g.N[k], g.W[k]; tr = C.cKDTree(P); nb = tr.query_ball_point(P, R, workers=2); A = np.array([np.average(t[(l := np.array([x for x in b if N[x]@N[i] > .9]))], axis=0, weights=W[l]) for i, b in enumerate(nb)]); sn = A@n; tau = np.linalg.norm(A-sn[..., None]*n, axis=-1); e = sn/2+np.hypot(sn/2, tau); i, z = np.unravel_index(e.argmax(), e.shape); return dict(MPa=round(float(e[i, z]), 2), 안전율=round(float(lim/e[i, z]), 2), 자리=P[i].round(1).tolist(), 깊이=float(DEP[z]), 막MPa=round(float(e[i, 1]), 2))
def face(g, u, P, N, W, R=1., lim=C.S_BOND):      # 살 속에 있는 접착 면 (고리·입술 바깥 면): 면 위 점의 힘, 면 안에서만 평균
    S = at(g, u, P); T = np.empty((len(P), 3, 3))
    for q, (i, j) in enumerate(C.VOI): T[:, i, j] = T[:, j, i] = S[:, q]
    t = np.einsum('kij,kj->ki', T, N); nb = C.cKDTree(P).query_ball_point(P, R, workers=2); A = np.array([np.average(t[(l := np.array([x for x in b if N[x]@N[i] > .9]))], axis=0, weights=W[l]) for i, b in enumerate(nb)]); sn = (A*N).sum(1); tau = np.linalg.norm(A-sn[:, None]*N, axis=1); e = sn/2+np.hypot(sn/2, tau); i = int(e.argmax()); return dict(MPa=round(float(e[i]), 2), 안전율=round(float(lim/e[i]), 2), 자리=P[i].round(1).tolist(), 점수=len(P))
class Light:      # 저장된 마디 자리 X 만으로 만든 읽기용 격자 (잔 칸을 안 만들어 메모리 1 GB 밑)
    locate = Q.Grid.locate
    def __init__(g, X, h, V, F, walls, lay=None, solid=None, n=6, E=C.E_PLA):
        X = np.asarray(X, float); g.h, g.n, g.d, g.E, g.nn, g.X = h, n, h/n, E, len(X), X; g.lo = X.min(0); I = np.rint((X-g.lo)*2/h).astype(np.int64); g.D = I.max(0)//2; r3 = g.D*2+1; key = np.ravel_multi_index(I.T, r3); o = np.argsort(key); ks = key[o]
        c = I[(I % 2 == 0).all(1) & (I < 2*g.D).all(1)]//2; q = (c[:, None]*2+(Q.ND[None]+1)).astype(np.int64); k = np.ravel_multi_index(q.reshape(-1, 3).T, r3); j = np.minimum(np.searchsorted(ks, k), len(ks)-1); ok = (ks[j] == k).reshape(-1, 20).all(1); c = c[ok]; con = o[j].reshape(-1, 20)[ok]; ck = np.ravel_multi_index(c.T, g.D); p = np.argsort(ck); g.ck, g.con, g.cell = ck[p], con[p], c[p]; g.cx = g.lo+(g.cell+.5)*h
        g.P, g.N, g.W = Q.surf_samples(np.asarray(V, float), np.asarray(F), 1.); q_ = g.P-.3*g.N; g.tw = .5*walls(q_)
        if lay: g.tw = np.where(np.abs(g.N[:, lay[0]]) > .9, lay[1], g.tw)
        if solid: g.tw = np.where(solid(q_), 99., g.tw)
