"""날개 1 채움을 바꾸면 뿌리 닿음 힘이 달라지는지 (12-25). 몸통 옆벽 무름 (칸 6 mm 격자, 빠른 근사) 에 날개 뿌리 무름 (fea_local wside 의 WFLEX) 을 더해 root_contact 로 다시 풂.
FEA_WORK=<폴더> RIB=303,4 python tools/root_recheck.py <이름=flex pkl> ... -> results_2m/root_recheck.json"""
import sys, json, pickle, datetime, numpy as np; a = sys.argv[1:]; sys.argv = ['x', '6']; import fea_body as B, root_contact as RC, fea_global as FG; B.D['names'] = FG.names()
g = B.grid(6.); B.supports(g); g.solve_setup(); PT = RC.patches(g, B.G, B.P['CP']); A = RC.flex(g, PT); bm = RC.beam(); W = {'날개 단단 (지금까지)': None, **{q.split('=')[0]: pickle.load(open(B.C.WORK/(q.split('=')[1]+'.pkl'), 'rb')) for q in a}}; R = {}
VR = (('비움 0.7', {}), ('비움 0.2 클램프 3000', dict(rel=.2, kj=3000.)))
if '단단함' in __import__('os').environ.get('RKC', ''): VR = tuple((f'비움 {r} kj {k:.0f} p0 {p0:.0f}', dict(rel=r, kj=k, p0=p0)) for k, p0 in ((410., 142.), (660., 50.), (20000., 300.)) for r in (.7, .2))      # 클램프 22 의 세 안 (12-25)
def add(w):
    if w is None: return A
    nf, aw = w; ix = {f'뿌리판 x{x:.0f} {u}': i for i, (x, u) in enumerate(nf)}; M = A.copy()
    for i, p in enumerate(PT):
        for j, q in enumerate(PT):
            if p[1] == q[1] and p[0] in ix and q[0] in ix: M[i, j] += aw[ix[p[0]], ix[q[0]]]
    return M
for c in [c for c in B.D['cases'] if '네 발 15.6' in c and '짐' in c]:
    L = RC.forces(B.D, c)
    for vn, kw in VR:
        for n, w in W.items():
            _, N, _ = RC.solve(bm, PT, add(w), L, **kw); d = {f'{p[0]} {p[1]:+d}': round(float(v), 1) for p, v in zip(PT, N) if v > .5}; s = lambda f: round(sum(v for k, v in d.items() if f(k)))
            R[f'{c} | {vn} | {n}'] = dict(클램프=[s(lambda k: '클램프 +' in k), s(lambda k: '클램프 -' in k)], 뿌리판=[s(lambda k: '뿌리판' in k and '+1' in k), s(lambda k: '뿌리판' in k and '-1' in k)], x259뒤=[s(lambda k: any(q in k for q in ('x259', 'x285', 'x325')) and '+1' in k), s(lambda k: any(q in k for q in ('x259', 'x285', 'x325')) and '-1' in k)], x285뒤=[s(lambda k: any(q in k for q in ('x285', 'x325')) and '+1' in k), s(lambda k: any(q in k for q in ('x285', 'x325')) and '-1' in k)], 자리=d); r = R[f'{c} | {vn} | {n}']; print(c[13:], '|', vn, '|', n, {k: v for k, v in r.items() if k != '자리'})
(B.C.ROOT/('results_2m/root_recheck'+('_clamp' if len(VR) > 2 else '')+'.json')).write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 옆벽무름_대각=A.diagonal().round(6).tolist(), 경우=R), ensure_ascii=False, indent=1), encoding='utf8')
