"""이미 푼 몸통 변위장을 다시 풀지 않고 겉면 값 (막 + 휨) 으로 다시 읽기 (12-25 독립 점검). 옛 읽기와 나란히.
FEA_WORK=<폴더> RIB=303,4 python tools/fea_reread.py <변위 npz> -> results_2m/fea_reread.json. npz = X (마디), names, U"""
import sys, json, datetime, numpy as np; f_ = sys.argv[1]; sys.argv = ['x', '3', '--var=nolid']; import fea_body as B, fea_surf as SF, fea_grid as Q, fea_core as C
new = B.LW; d = np.load(f_, allow_pickle=True); g = SF.Light(d['X'], 3., *B.G['geo']['body_pads'], B.walls, B.LAY, B.solid); print('칸', len(g.ck), '마디', g.nn); J0 = json.loads((C.ROOT/'results_2m/fea_body.json').read_text(encoding='utf8'))['칸 3.0 mm 고침: 고른안_정적']['경우']
q_ = g.P-.3*g.N; fl = np.abs(g.N[:, 0]) > .9; g.tw_real = np.where(fl | (g.tw > 50), g.tw, .5*new(B.walls(q_))); RG = {n: B.ringpts(a, x) for n, a, x in (('1-2', 'col1', -1e9), ('2-3', 'lip', B.J23+.3))}; R = {}
for k, u in zip(d['names'], d['U']):
    u = u.astype(float); OL = J0[str(k)]; FS = SF.field(g, u); r = {}
    for n, fn in {**B.REG, '옆벽 (뿌리 판 자리)': lambda x: (x[..., 0] > 206) & (x[..., 0] < 300) & (np.abs(x[..., 1]) > 45) & (x[..., 2] > 30)}.items(): a, b = OL['부위'].get(n, {}), SF.hot(g, u, (1, 0, 0), B.excl, fn, FS=FS); r[n] = {c: dict(옛=a.get(c), 새=b.get(c)) for c in ('층 안', '층 사이')}
    for n, J in (('1-2', B.J12), ('2-3', B.J23)):
        o = OL['이음12_접착' if n == '1-2' else '이음23_접착']; r['접착 '+n] = dict(맞댄면=dict(옛=o['맞댄 면'], 새=SF.bond(g, u, None, None, None, (np.abs(g.P[:, 0]-J) < .8) & (np.abs(g.N[:, 0]) < .3), (1., 0, 0))), 고리면=dict(옛=o['고리 면'], 새=SF.face(g, u, *[a+0. for a in RG[n][:3]], R=1.5)))
    R[str(k)] = r; print('\n'+str(k), flush=True); [print('  ', n, {c: tuple((q[w] or {}).get('안전율') for w in ('옛', '새'))+((q['새'] or {}).get('자리'),) for c, q in v.items()}, flush=True) for n, v in r.items()]
M = {n: {c: {w: min(((R[k][n][c][w] or {}).get('안전율', 99), k, str((R[k][n][c][w] or {}).get('자리'))) for k in R) for w in ('옛', '새')} for c in next(iter(R.values()))[n]} for n in next(iter(R.values()))}
print('\n최저'); [print(n, c, v['옛'][0], '->', v['새'][0], v['새'][1:]) for n, a in M.items() for c, v in a.items()]
(C.ROOT/'results_2m/fea_reread.json').write_text(json.dumps(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 주의='칸 3 mm. 벽은 풀이 때 줄 수 x 0.5 mm, 읽을 때 실제 두께로 환산 (추정). 확대 풀이 (2, 1.5 mm) 는 변위장이 없어 다시 풀어야 함', 최저=M, 경우=R)), ensure_ascii=False, indent=1), encoding='utf8')
