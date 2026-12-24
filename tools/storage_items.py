"""12-23 보관통: 떼어 낸 부품의 실제 도형 (비행기 자리, mm) 을 만들어 STL 캐시로. storage_case.py 가 부름.
날개 묶음 = check_fold 와 같은 조합 (날개 STL + 피토 + 허브·ESC·고리 + 관절 + 접은 팔 90도, 프롭 뗌). 몸통 묶음 = storage_parts 와 같은 조합.
V 판 = 판 자리 (u, v, w). 나머지 (프롭·스파·다리·렌치) 는 단순 도형 (크기 = storage_parts.json, 폭·두께 추정)."""
import sys, pathlib, json, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params, fold as F, make_boom_mounts as BM, pitot as PI, vtail as VTL
ROOT = pathlib.Path(__file__).resolve().parent.parent
CACHE = ROOT/'results_2m/_storage_cache'
def ld(g): return M.man(trimesh.load(next(iter(sorted(M.OUT.glob(g))))))
def build():
    p = v3_params.read(); D = M.design(p); out = {}
    wing = ld('02_날개_오른쪽*'); kit = M.add(*[m for _, m, _ in PI.kit()], *PI.holder())
    esc = M.add(BM.esc(p, 0, BM.ESC_LONG), BM.esc(p, 1, BM.ESC_LONG)); col = M.add(*D['collars'].values())
    st = M.add(*[F.still(p, k)+F.cx(p, *F.tubes(p, k)[0], 25) for k in (0, 1)])
    arms = [F.turn(p, k, M.add(F.cx(p, *F.tubes(p, k)[1], 25), F.half(p, k), F.motor(p, k), F.ring(p, k, 36)), 90) for k in (0, 1)]
    out['wingR'] = M.add(wing, kit, D['block'], esc, col, st, *arms)
    out['wingL'] = M.mir(M.add(wing, D['block'], esc, col, st, *arms))       # 왼쪽 = 거울 (피토 없음)
    FP, COL, plug, _ = M.fuselage(p, M.SRC); V = VTL.VT
    import nose_mount as NM; mot = M.add(*NM.motor(p['trZ']).values(), NM.adapter(p['trZ']), NM.ring(p['trZ'], p['plugDX']))      # 12-24 AT3520 실물 크기 + 어댑터 + 코 고리 (프롭 뗌)
    tube = M.cyl((p['L']-p['tbIn'], 0, V['ZT']), (V['x1T'], 0, V['ZT']), 22)
    import legs2 as L2; lg, _ = L2.make(p, M.add(*FP), COL[0]); PADS = [m for n, m in lg.items() if n.startswith('in_')]      # 12-24 다리 안쪽 받침은 몸통에 붙어 있음
    foam = lambda x: [M.box(x-15, x+15, s*121.5-25, s*121.5+25, L2.ZG, L2.ZF) for s in (1, -1)]; flat = np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, 0]])      # 눕힘: 통 x = 비행기 y, y = z, z = x
    for k, n in (('legF', 'front'), ('legR', 'rear')): out[k] = M.add(lg[n], *foam(L2.LEG[n]['foot'])).transform(flat)
    out['body'] = M.add(*FP, *COL, plug, M.battery_lid(p), M.rear_lid(p, M.SRC), *PADS, tube, VTL.block(), mot)
    VP = VTL.parts(); s = 1; Ti = np.linalg.inv(np.r_[VTL.T(1), [[0, 0, 0, 1]]])[:3]
    out['vpanel'] = M.add(VP['V 판 오른쪽 고정 뿌리'], VP['V 판 오른쪽 고정 끝'], VP['러더베이터 오른쪽 뿌리'], VP['러더베이터 오른쪽 끝'], *VTL.hard(1).values()).transform(Ti)
    CACHE.mkdir(exist_ok=True)
    for k, m in out.items(): M.tm(m).export(CACHE/f'{k}.stl')
    return out
def load(force=False):
    ks = ('wingR', 'wingL', 'body', 'vpanel', 'legF', 'legR')
    if force or not all((CACHE/f'{k}.stl').exists() for k in ks): build()
    return {k: M.man(trimesh.load(CACHE/f'{k}.stl')) for k in ks}
if __name__ == '__main__':
    o = load(True)
    for k, m in o.items(): b = m.bounding_box(); print(k, [round(v, 1) for v in b], [round(b[i+3]-b[i], 1) for i in range(3)], round(m.volume()/1e3, 1), 'cm3')
