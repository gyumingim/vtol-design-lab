"""같은 온몸통 3 mm 변위로 상자 안 도형만 바꿔 견줌: 3 mm 변위 → 1.5 mm 상자 → 그 속 0.5 mm 상자. 온몸통은 다시 안 풂 = 상자 밖 단단함은 그대로라는 가정.
python tools/box_swap.py <VAR> <큰 상자 x0:x1:y0:y1:z0:z1> <잔 상자> "<이름=geom.pkl>,.." "<경우>" ...   ($FEA_WORK 에 VAR 의 온몸통 풀이) -> results_2m/box_swap.json. 이름만 쓰면 VAR 의 도형 그대로. 읽는 곳 = 살을 자른 면에서 3 mm (1.5 mm 상자는 5) 안쪽, 상자가 살 밖으로 나간 쪽은 끝까지 (12-26: 바닥 z 0~2 가 안 읽히던 것 고침). 이름=geom.pkl@덧댐;덧댐 = 그 도형의 VTOL_PADS (덧댄 자리의 벽 줄 수·채움). 잔 상자는 쉼표로 여럿"""
import os, sys, json, glob, pickle, hashlib, datetime, numpy as np; VAR, b1, b2, GS, *CS = sys.argv[1:]; sys.argv = ['x', '3', '--var='+VAR]
import fea_body as B, root_contact as RC, fea_global as FG, fea_grid as Q, fea_surf as SF; from fea_body import C; W = C.WORK; bxs = [tuple((q[2*i], q[2*i+1]) for i in range(3)) for q in ([float(v) for v in b.split(':')] for b in (b1, *b2.split(',')))]
if CS[0].startswith('자동:'):      # fea_boxread 표에서 그 상자의 종류·무리별 가장 나쁜 경우들
    CS = list(dict.fromkeys(t[-1].replace(' 의심', '') for t in json.loads((C.ROOT/'results_2m/fea_boxread.json').read_text(encoding='utf8'))[f'{VAR} 1.5']['표'] if t[0].startswith(CS[0][3:]))); print('고른 경우', CS, flush=True); assert CS
BXS = bxs; src = open(C.ROOT/'tools/fine_truth.py', encoding='utf8').read(); hd = src[src.index("src_ = open"):src.index("for NM, bx in zip")]; exec(compile(hd, 'fine_truth.py', 'exec'))      # 하중 다시 만들기는 fine_truth 와 같은 코드: g, z0, REC, mk, K_
TF = TF or lidf(CS)
def box(V, F, h, n, bx, par, Up, kk):      # par 격자의 변위 Up 을 자른 면에 주고 풂. 힘은 온몸통과 같은 것 + 뚜껑 나사 힘
    gf = mk(V, F, h, n); on = np.zeros(len(gf.P), bool)
    for a in range(3):
        for v in bx[a]: on |= (np.abs(gf.P[:, a]-v) < 1e-2) & (np.abs(gf.N[:, a]) > .99)
    pt, kw = gf.P[on], kk*gf.W[on]; i, s = par.locate(pt); far = np.abs(pt-par.cx[i]).max(1)-par.h/2; Nq = Q.shp(s)[0]; gf.spring(pt, kw); FF = []
    for c in CS:
        ub = np.einsum('ma,max->mx', Nq, Up[c][par.con[i]]); pr, fr, ac = REC[c]; ins = np.all([(pr[:, a] > bx[a][0]+1e-3) & (pr[:, a] < bx[a][1]-1e-3) for a in range(3)], 0); f = gf.fpoint(pt, ub*kw[:, None])+B.selfw(gf, ac); f = f+gf.fpoint(pr[ins], fr[ins]) if ins.any() else f
        f = f+lidadd(gf, bx, TF[c]); ns = sum(bx[0][0]+3 < x < bx[0][1]-3 and bx[1][0]+3 < y < bx[1][1]-3 for x, y in B.SCR)
        FF.append(f)
    print('상자', h, '칸', len(gf.ck), '틈을 이은 칸', len(gf.bridge()), '나사 힘', ns, '자른 면이 부모 칸 밖으로 나간 거리 mm 최대', round(float(far.max()), 2), flush=True); gf.solve_setup(); U = gf.solve(np.array(FF)); gf.S.free(); return gf, dict(zip(CS, [np.asarray(u, float) for u in U]))
PADS0 = B.MV.PADS; OUT = {}; V0 = B.G['geo']['body_pads']; U0 = {c: z0['U'][list(z0['names']).index(c)].astype(float) for c in CS}
for q in GS.split(','):
    nm, _, fp = q.partition('='); fp, _, pd_ = fp.partition('@'); B.MV.PADS = [tuple(map(float, t.split(':'))) for t in pd_.split(';')] if pd_ else PADS0; B.G['geo']['body_pads'] = pickle.load(open(fp, 'rb'))['geo']['body_pads'] if fp else V0; par, Up = g, U0
    for bx, h, n, kk, mg in ((bxs[0], 1.5, 12, 3e3, 5), *((b, .5, 6, 3e4, 3) for b in bxs[1:])):
        gf = U = kd = tr = FS = None; __import__('gc').collect(); gf, U = box(*B.cutgeo(bx), h, n, bx, par, Up, kk); kd = K_['kinds'](gf); tr = C.cKDTree(gf.P); inn = __import__('read_range').inside(gf.P, gf.N, bx, mg)[0]; __import__('read_range').note(gf.P, gf.N, gf.W, bx, inn, B.excl, f'{nm} {h}'); z = gf.P[:, 2]; nz = gf.N[:, 2]
        RG = {'온 상자': np.ones(len(z), bool), '바깥 모서리 (z 61.5 위)': (z > 61.5) & (nz > -.3), '턱 바닥 모서리 (z 58.5~61.5)': (z > 58.5) & (z <= 61.5) & (nz > -.3), '안쪽 비스듬·아래 면': nz <= -.3}
        for q_ in filter(None, os.environ.get('BS_REG', '').split(',')): k_, _, r_ = q_.partition('='); v_ = [float(t) for t in r_.split(':')]; RG['자리 '+k_] = (gf.P[:, 0] > v_[0]) & (gf.P[:, 0] < v_[1]) & (np.abs(gf.P[:, 1]) > v_[2]) & (np.abs(gf.P[:, 1]) < v_[3]) & (z > v_[4]) & (z < v_[5])      # $BS_REG 이름=x0:x1:|y|0:|y|1:z0:z1,..
        for c in CS:
            FS = SF.field(gf, U[c], None, h > 1); i_ = lambda x: tr.query(x, workers=2)[1]
            for r, m in {**RG, **{'종류 '+w: kd == k for k, w in enumerate(('평벽', '모서리', '구멍'))}}.items():
                v = SF.hot(gf, U[c], (1, 0, 0), B.excl, lambda x: inn(x) & m[i_(x)], FS=FS)
                if v: OUT[f'{nm} | {h} {bx[2]} | {c} | {r}'] = v; print('바꿈 |', nm, '|', h, bx[2], '|', c, '|', r, '|', ' | '.join(f"{e['안전율']} {e['자리']}" for e in v.values()), '|', '의심' if any(e.get('의심') for e in v.values()) else '', flush=True)
        if h > 1: par, Up = gf, U
(C.ROOT/'results_2m/box_swap.json').write_text(json.dumps(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 값=OUT)), ensure_ascii=False, indent=1), encoding='utf8')
