"""날개 뿌리 클램프의 힘과 벌어짐 (12-25, 핀 끝 M4 볼트 + 접시스프링 5장 410 N/mm 142 N, 또는 압축 스프링 60 N/mm 100 N). 몸통 옆벽 무름 (칸 6 mm) + 날개 뿌리 무름 (fea_local wside 의 WFLEX) 으로 root_contact 를 풂.
FEA_WORK=<폴더> RIB=303,4 python tools/root_clamp.py <날개 flex pkl 이름> -> results_2m/root_clamp.json. 음의 g 와 돌풍은 당김 3.8 g 경우의 힘을 비율로 바꾼 것 (추정)."""
import sys, json, pickle, datetime, numpy as np; fx = sys.argv[1]; sys.argv = ['x', '6']; import fea_body as B, root_contact as RC, fea_global as FG; B.D['names'] = FG.names(); f_ = B.C.WORK/'flex6.pkl'
g = B.grid(6.); PT = RC.patches(g, B.G, B.P['CP'])
if f_.exists(): A = pickle.load(open(f_, 'rb'))
else: B.supports(g); g.solve_setup(); A = RC.flex(g, PT); pickle.dump(A, open(f_, 'wb'))
bm = RC.beam(); nf, aw = pickle.load(open(B.C.WORK/(fx+'.pkl'), 'rb')); ix = {f'뿌리판 x{x:.0f} {u}': i for i, (x, u) in enumerate(nf)}; M = A.copy(); R = {}
for i, p in enumerate(PT):
    for j, q in enumerate(PT):
        if p[1] == q[1] and p[0] in ix and q[0] in ix: M[i, j] += aw[ix[p[0]], ix[q[0]]]
sc = lambda L, k: [(a, r, np.asarray(F)*k, np.asarray(m)*k) for a, r, F, m in L]; cs = {k: RC.forces(B.D, k) for k in B.D['cases']}; p0 = '당김 3.8 g + 앞 모터'; cs['돌풍 5 g (3.8 g 를 늘림)'] = sc(cs[p0], 5/3.8); cs['음의 1.9 g (3.8 g 의 -0.5배)'] = sc(cs[p0], -.5); cs['가만히 (힘 없음)'] = sc(cs[p0], 1e-9)
for c, L in cs.items():
    for kj, pre in ((70., 105.), (60., 100.), (40., 100.), (90., 100.), (410., 142.), (300., 142.), (600., 142.), (20000., 300.)):
        for wn, W_ in (('날개 무름 넣음', M), ('날개 단단 (나쁜 쪽)', A)):
            for rel in (.7, .2):
                _, N, _ = RC.solve(bm, PT, W_, L, kj=kj, p0=pre, rel=rel); h = len(PT)//2; cl = [float(N[h-1]), float(N[-1])]; pl = [float(N[:h-1].sum()), float(N[h:-1].sum())]
                R[f'{c} | kj {kj:.0f} | {wn} | 비움 {rel}'] = dict(클램프N=[round(x) for x in cl], 뿌리판N=[round(x) for x in pl], 바깥으로밀림mm=[round((x-pre)/kj, 3) for x in cl], 뿌리안떨어짐=[x > 1 for x in pl], 뿌리틈mm=[[round(float(x), 3) for x in RC.solve.gap[a:b]] for a, b in ((0, h-1), (h, 2*h-1))])
(B.C.ROOT/'results_2m/root_clamp.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 날개무름=fx, 경우=R), ensure_ascii=False, indent=1), encoding='utf8')
for k, r in R.items():
    if '비움 0.2' in k and ('kj 70 ' in k or '20000' in k and '끌림' in k): print(k, r)
for kj in ('70', '60', '40', '90', '410', '300', '600', '20000'):
    for t in ('네 발', '참고', ''): S = [(max(r['클램프N']), k) for k, r in R.items() if f'kj {kj} ' in k and (t in k if t else not any(q in k for q in ('네 발', '참고', '한 발')))]; print('최대 클램프 힘 kj', kj, t or '비행·그 밖', max(S))
