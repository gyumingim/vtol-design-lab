"""12-23 보관통: 떼어 낸 부품의 실제 도형 (비행기 자리, mm) 을 만들어 STL 캐시로. storage_case.py 가 부름.
날개 묶음 = check_fold 와 같은 조합 (날개 STL + 피토 + 허브·ESC·고리 + 관절 + 접은 팔 90도, 프롭 뗌). 몸통 묶음 = storage_parts 와 같은 조합.
V 판 = 판 자리 (u, v, w). 나머지 (프롭·스파·다리·렌치) 는 단순 도형 (크기 = storage_parts.json, 폭·두께 추정)."""
import sys, pathlib, json, hashlib, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params, fold as F, make_boom_mounts as BM, pitot as PI, vtail as VTL
ROOT = pathlib.Path(__file__).resolve().parent.parent
CACHE = ROOT/'results_2m/_storage_cache'
# 12-24 출력 부품마다 어느 묶음에 들어 있나 (STL 앞 두 자리). 새 부품이 생기면 여기에 안 적힌 채로는 못 지나감 (전에 06 타공판이 빠져 받침 2 와 겹쳤음)
WHERE = {'01': '몸통', '06': '몸통', '10': '몸통', '11': '몸통', '19': '몸통', '22': '몸통', '28몸통': '몸통', '29': '몸통', '30': '몸통', '31': '몸통', '32': '몸통', '33': '몸통',
         '02': '날개', '03': '날개', '20': '날개', '24': '날개', '26': '날개', '27': '날개', '28날개': '날개', '07': '다리', '08': '다리', '36': '다리', '38': '다리', '12': 'V판', '13': 'V판', '43': '날개', '44': 'V판', '45': '몸통', '46': '몸통', '47': '몸통', '48': '몸통', '49': '날개', '50': '몸통',
         '21': '스파 속에 붙음 (관 끝 밖으로 안 나옴)', '04': '빼기용 (출력 안 함)', '23': '시험대', '40': '시험 조각', '41': '재료 시편', '42': '벽 굽힘 시편', '51': '꼬리 끝 마무리: 빼서 앞 프롭 옆 빈 곳에 (몸통 묶음이 통보다 길어짐)', '34': '짐판: 짐 달 때만, 떼어 따로 둠 (통에 자리 없음)'}
def key_of(name): k = name[:2]; return k if k != '28' else '28몸통' if '몸통' in name else '28날개'
def coverage(used):
    """출력 STL 이 모두 묶음 표에 있고, 표에 적은 묶음에 실제로 넣었나. used = {묶음: 넣은 번호}"""
    ks = sorted({key_of(f.name) for f in M.OUT.glob('*.stl')}); bad = [f'묶음 표에 없는 출력 부품 {k}' for k in ks if k not in WHERE]
    return bad+[f'{k} 가 {WHERE[k]} 묶음 도형에 빠짐' for k in ks if WHERE.get(k) in used and k not in used[WHERE[k]]]
def stamp():
    h = hashlib.sha1(); here = pathlib.Path(__file__).parent
    for f in [*sorted(M.OUT.glob('*.stl')), *(here/n for n in ('storage_items.py', 'make_v3.py', 'legs2.py', 'fold.py', 'make_boom_mounts.py', 'pitot.py', 'vtail.py', 'nose_mount.py', 'rootconn.py', 'surf.py', 'avionics.py', 'tail_cover.py'))]: h.update(f.read_bytes())
    return h.hexdigest()
def strips(wing, h=.7):      # 12-25 날개 이음 PLA 띠 (0.6) + 풀 0.1, 오른쪽. 아직 안 합친 초안이지만 통 자리는 미리 비움. 폭은 가장 넓은 겹, 2-3 아랫면은 x 316~343 만 (허브와 붐 관을 피함)
    from shapely.geometry import Polygon, box as sb; o = []; t = M.tm(wing)
    for y, w, lo0, lo1 in ((193.5, 30, 155., 349.5), (369.3, 34, 316., 343.)):
        d = max(t.section([0, 1, 0], [0, y, 0]).discrete, key=lambda q: np.ptp(q[:, 0]))[:, [0, 2]]; po = Polygon(d).buffer(0); xs = np.linspace(150., 352., 80); mid = [(x, float(np.mean(po.intersection(sb(x-.05, -200, x+.05, 300)).bounds[1::2]))) for x in xs]; ring = po.buffer(h, join_style=1)-po
        for top, a, b in ((1, 155., 349.5), (0, lo0, lo1)):
            z = 300 if top else -200; q = ring & Polygon([*mid, (xs[-1], z), (xs[0], z)]).buffer(0) & sb(a, -200, b, 300); q = max(q.geoms, key=lambda g: g.area) if hasattr(q, 'geoms') else q; c = np.array(q.exterior.coords)[:-1]; c = c if q.exterior.is_ccw else c[::-1]
            o.append(M.m3.Manifold.extrude(M.m3.CrossSection([c]), w).rotate([90, 0, 0]).translate([0, y+w/2, 0]))
    return M.add(*o)
def ld(g): return M.man(trimesh.load(next(iter(sorted(M.OUT.glob(g))))))
def build():
    p = v3_params.read(); D = M.design(p); out = {}
    wing = ld('02_날개_오른쪽*'); kit = M.add(*[m for _, m, _ in PI.kit()], *PI.holder(), *__import__('avionics').rangef(M.man(trimesh.load(next(M.SRC.glob('02_*+Y*')))))); import avionics as AV, tail_cover as TCV      # 12-25 거리 센서·꽂이
    wing = wing+strips(wing)
    esc = M.add(BM.esc(p, 0, BM.ESC_LONG), BM.esc(p, 1, BM.ESC_LONG)); col = M.add(*D['collars'].values())
    st = M.add(*[F.still(p, k)+F.cx(p, *F.tubes(p, k)[0], 25) for k in (0, 1)])
    arms = [F.turn(p, k, M.add(F.cx(p, *F.tubes(p, k)[1], 25), F.half(p, k), F.motor(p, k), F.ring(p, k, 36)), 90) for k in (0, 1)]
    import rootconn as RC, surf as SF; arm = lambda B: M.add(SF.arm_solid(B), SF.wcyl(SF.ushaft(B), B['v0']+B['S']['r'], SF.wtop(B), SF.wrod(B)+1, 4)); ail = M.add(*M.aileron(M.SRC), SF.wing_bay()[1], arm(SF.ailB()[0]).transform(SF.L2W)); con = RC.holder_wing()+RC.male()      # 12-24 에일러론·뿌리 커넥터도 (전에는 빠졌음). 12-25 혼·뚜껑·서보 팔 포함
    out['wingR'] = M.add(wing, ail, con, kit, D['block'], esc, col, st, *arms)
    out['wingL'] = M.mir(M.add(wing, ail, con, D['block'], esc, col, st, *arms))       # 왼쪽 = 거울 (피토 없음)
    FP, COL, plug, _ = M.fuselage(p, M.SRC); V = VTL.VT
    import nose_mount as NM; mot = M.add(*NM.motor(p['trZ']).values(), NM.adapter(p['trZ']), NM.ring(p['trZ'], p['plugDX']))      # 12-24 AT3520 실물 크기 + 어댑터 + 코 고리 (프롭 뗌)
    tube = M.cyl((p['L']-p['tbIn'], 0, V['ZT']), (V['x1T'], 0, V['ZT']), 22)
    import legs2 as L2; plate = next(M.man(t) for n, t in L2.placed() if n == '타공판')
    flat = np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, 0]])      # 눕힘: 통 x = 비행기 y, y = z, z = x
    for k, n in (('legF', 'front'), ('legR', 'rear')): out[k] = M.add(*L2.frame(n).values(), *[f(n, s) for f in (L2.legtube, L2.rubber, L2.stopbolt) for s in (1, -1)]).transform(flat)      # ⊓ 틀 한 벌 (발캡까지)
    cr = M.add(*M.clamp()); rc = RC.holder_body()+RC.female(); B = {'01': M.add(*FP, *COL), '06': plate, '10': M.rear_lid(p, M.SRC), '11': VTL.block(), '19': plug, '22': cr+M.mir(cr), '28몸통': rc+M.mir(rc), '29': M.battery_lid(p),
         '30': M.add(*M.strap_legs(p)), '31': M.add(*M.battery_stop(p)), '32': mot, '33': mot, '관': tube, '50': TCV.sleeve()}
    B['29'] = AV.lid_cut(B['29']); AP = AV.parts(p, M.add(*FP), M.add(*COL)); B.update({k: M.add(*[m for n, m in AP.items() if n[:2] == k]) for k in ('45', '46', '47', '48')}); B['전장'] = M.add(*[m for m, _, _ in AV.boxes().values()])      # 12-25
    out['body'] = M.add(*B.values())
    bad = coverage({'몸통': set(B), '날개': {'02', '03', '20', '24', '26', '27', '28날개', '43', '49'}, '다리': {'07', '08', '36', '38'}, 'V판': {'12', '13', '44'}}); assert not bad, bad
    VP = VTL.parts(); s = 1; Ti = np.linalg.inv(np.r_[VTL.T(1), [[0, 0, 0, 1]]])[:3]
    out['vpanel'] = M.add(VP['V 판 오른쪽 고정 뿌리'], VP['V 판 오른쪽 고정 끝'], VP['러더베이터 오른쪽 뿌리'], VP['러더베이터 오른쪽 끝'], *VTL.hard(1).values()).transform(Ti)+SF.tail_bay()[1]+arm(SF.tailB())
    CACHE.mkdir(exist_ok=True)
    for k, m in out.items(): M.tm(m).export(CACHE/f'{k}.stl')
    (CACHE/'stamp.txt').write_text(stamp()); return out
def load(force=False):
    ks = ('wingR', 'wingL', 'body', 'vpanel', 'legF', 'legR')
    if force or not (CACHE/'stamp.txt').exists() or (CACHE/'stamp.txt').read_text() != stamp() or not all((CACHE/f'{k}.stl').exists() for k in ks): build()
    return {k: M.man(trimesh.load(CACHE/f'{k}.stl')) for k in ks}
if __name__ == '__main__':
    o = load(True)
    for k, m in o.items(): b = m.bounding_box(); print(k, [round(v, 1) for v in b], [round(b[i+3]-b[i], 1) for i in range(3)], round(m.volume()/1e3, 1), 'cm3')
