"""12-25 날개 클램프 볼트 안 부품 초안 (오른쪽, 왼쪽 거울). 턱·레버·M3 축·판 용수철 없음. 받침만 출력 (PETG).
힘 길: 날개 핀 (Ø10 Al, 끝 M4 탭) <- 어깨볼트 (어깨 Ø5 x 30, M4) 머리 -> M5 와셔 -> 금형스프링 12 x 6 x 25 -> M5 와셔 -> 받침 코 -> 몸통 벽 안쪽.
조임 멈춤 = 어깨볼트 어깨가 핀 끝에 닿음: 끝까지 조이면 스프링 눌림이 항상 같음. python tools/clamp_bolt_parts.py -> results_2m/clamp_bolt/. 계산값, 실물 시험 전. 풀이 합격 전에는 뽑지 않음."""
import sys, json, pathlib, datetime, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, fea_core as C, numpy as np, manifold3d as m3, trimesh
CP = M.CP; X, Z = CP['x'], CP['z']; cyl = lambda y0, y1, d: M.cyl((X, y0, Z), (X, y1, Z), d)
D = dict(핀끝y=46.2, 핀구멍=10.3, 핀구멍끝y=45.7, 볼트구멍=5.6, O링자리=(7.5, 1.5), 코바깥=12.2, 코앞면y=41.7, 판y=(45.5, 49.4), 판폭=26.0, 판아래=16.0, 어깨길이=30.0, 와셔t=1.0, 스프링L0=25.0, 스프링k=70.2)
def cone(y0, d0, y1, d1): return M.man(trimesh.creation.revolve([(0, y0), (d0/2, y0), (d1/2, y1), (0, y1)], sections=96)).rotate([-90, 0, 0]).mirror([0, 0, 1]).translate([X, 0, Z])      # y0 < y1
def part(dy=0., roof=0.):      # dy = 몸통 벽이 안쪽으로 두꺼워진 만큼 통째로 안쪽으로 (핀 끝도 같이), roof = 뚜껑 턱을 피해 지붕을 낮춘 mm
    c = D; w = c['판폭']/2; pl = M.prism_y([(X-w, Z-c['판아래']), (X+w, Z-c['판아래'])]+[(X+u, z-.1) for u, z in CP['roof']], *c['판y'])
    leg = m3.Manifold.hull_points([(X+u, y, Z+v) for u in (-9, 9) for y, v in ((45.6, -16), (45.6, -5), (41.7, -9), (41.7, -12))]); nose = cyl(c['코앞면y'], 45.6, c['코바깥'])+m3.Manifold.hull_points([(X+u, y, Z+v) for u, v in ((-5.3, 0), (5.3, 0), (-7, -8), (7, -8)) for y in (41.7, 45.6)]) 
    q = c['핀구멍']-1.6; t = (q-c['볼트구멍'])/2      # 턱: 둘레 0.8 mm 는 평평, 나머지 45도 (받침대 없이 뽑음)
    r = pl+leg+nose-cyl(c['핀구멍끝y'], 60, c['핀구멍'])-cone(c['핀구멍끝y']-t, c['볼트구멍'], c['핀구멍끝y']+.001, q)-cyl(30, 60, c['볼트구멍'])-cyl(c['코앞면y']-1, c['코앞면y']+c['O링자리'][1], c['O링자리'][0])      # O링 4.5x1: 풀었을 때 와셔·스프링이 볼트에 꿰인 채 나오게
    if roof: q_ = M.prism_y([(X-40, Z-40), (X+40, Z-40), (X+40, CP['roof'][-1][1]-roof)]+[(X+u, z-roof) for u, z in CP['roof'][::-1]]+[(X-40, CP['roof'][0][1]-roof)], 30, 60); r = r ^ q_
    return r.translate([0, -dy, 0])
if __name__ == '__main__':
    r = part(); L1 = (D['코앞면y']-D['와셔t'])-(D['핀끝y']-D['어깨길이']+D['와셔t']); pre = D['스프링k']*(D['스프링L0']-L1); y1 = D['핀끝y']-D['어깨길이']
    HW = {'핀': cyl(D['핀끝y'], 60, 10), '어깨': cyl(y1, D['핀끝y'], 5), '머리': cyl(y1-4, y1, 8), '머리쪽 와셔': cyl(y1, y1+1, 10), '스프링': cyl(y1+1, y1+1+L1, 12), '받침쪽 와셔': cyl(D['코앞면y']-1, D['코앞면y'], 10)}
    G = pickle.load(open(C.WORK/'geom.pkl', 'rb'))['geo']; mk = lambda n: m3.Manifold(m3.Mesh(np.asarray(G[n][0], np.float32), np.asarray(G[n][1], np.uint32))); BD = {n: mk(n) for n in ('body', 'hatch')}
    R = {'만든때': datetime.datetime.now().isoformat(timespec='seconds'), '치수 mm': D, '스프링 끼운 길이 mm': L1, '처음 힘 N': round(pre), '0.75 mm 벌어질 때 N': round(pre+.75*D['스프링k']), '볼트 머리 y': [y1-4, y1], '받침 g': round(r.volume()*1.27e-3*.95, 2), '조각 수': len(r.decompose()), '부피 겹침 mm3': {f'{a} - {b}': round((p ^ q).volume(), 2) for a, p in {'받침': r, **HW}.items() for b, q in {**BD, '받침': r}.items() if a != b and not (a == '핀' and b == 'body' and 0)}, '빈틈 mm': {f'{a} - {b}': round(p.min_gap(q, 30), 2) for a, p in {'받침': r, **HW}.items() for b, q in BD.items()}}
    box = {a: [round(float(v), 1) for v in p.bounding_box()] for a, p in ((a, (p ^ BD['hatch'])) for a, p in HW.items()) if p.volume() > 0}; R['뒤 뚜껑과 겹친 자리 (x y z 작은쪽, 큰쪽)'] = box
    dst = pathlib.Path(__file__).resolve().parent.parent/'results_2m'/'clamp_bolt'; dst.mkdir(exist_ok=True)
    for s, m in (('오른쪽', r), ('왼쪽', r.mirror([0, 1, 0]))):
        q = m.rotate([90 if s == '왼쪽' else -90, 0, 0]); b = q.bounding_box(); q = q.translate([-(b[0]+b[3])/2, -(b[1]+b[4])/2, -b[2]]); t = M.tm(q); assert t.is_watertight and t.volume > 0; t.export(dst/f'22_날개볼트_받침_{s}_PETG_초안.stl'); R[f'{s} 출력 자세 크기'] = [round(float(v), 1) for v in t.extents]
    (dst/'clamp_bolt_parts.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8'); print(json.dumps(R, ensure_ascii=False, indent=1))
