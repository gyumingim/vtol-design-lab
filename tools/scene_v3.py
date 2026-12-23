"""v3 조립 모습 GLB (보기 전용). python tools/scene_v3.py  ->  v3_3d/scene.glb
출력 STL 은 출력 자세라서, make_v3 의 함수로 비행기 자리 그대로 다시 만든다. 카본관·붐·모터·프롭은 단순 원통 (모양만)."""
import sys, pathlib, json, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3 as M, fold as FO
ROOT = pathlib.Path(__file__).resolve().parent.parent; OUT = ROOT/'v3_3d'; OUT.mkdir(exist_ok=True)
V2 = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else M.SRC; V3 = M.OUT   # 몸통 원본: v3_src (코 한 곡선, 12-19) 가 있으면 그것
p = v3_params.read(); D = M.design(p); FP, COL, plug, seat = M.fuselage(p, V2)
sc = trimesh.Scene(); info = []
def put(name, m, grp, fold=None):
    t = m if isinstance(m, trimesh.Trimesh) else M.tm(m)
    sc.add_geometry(t, node_name=name, geom_name=name); info.append(dict(name=name, grp=grp)); fold and info[-1].update(fold=[int(v) for v in fold])
def tube(a, b, d):
    a, b = np.array(a, float), np.array(b, float); t = trimesh.creation.cylinder(radius=d/2, segment=[a, b], sections=48); return t
for i, m in enumerate(FP): put(f'몸통 조각 {i+1}', m, 'body')
for i, m in enumerate(COL): put(f'몸통 이음 고리 {i+1}', m, 'petg')
put('코 모터받침 플러그 (PETG)', plug, 'petg')
put('배터리 윗뚜껑', M.battery_lid(p, V2), 'lid'); mg1_, mg2_ = M.magnets(p); put('윗뚜껑 자석 (뚜껑 쪽)', mg1_, 'lid'); put('윗뚜껑 자석 (몸통 쪽)', mg2_, 'motor')      # 12-23
for n_, m_ in zip(('앞', '뒤'), M.strap_legs(p)): put(f'배터리 끈 다리 {n_}', m_, 'body')
put('날개 오른쪽', trimesh.load(next(V3.glob('02_날개_오른쪽*'))), 'wing')
put('날개 왼쪽', trimesh.load(next(V3.glob('02_날개_왼쪽*'))), 'wing')
for s_, g_ in (('오른쪽', '03_에일러론_오른쪽*'), ('왼쪽', '03_에일러론_왼쪽*')): put(f'에일러론 {s_}', trimesh.load(next(V2.glob(g_))), 'wing')      # 12-20: 전에는 에일러론이 빠져 있었음
put('붐 허브 오른쪽 (PLA 100 %)', D['block'], 'petg'); put('붐 허브 왼쪽 (PLA 100 %)', M.mir(D['block']), 'petg')
for n, m in zip(('받침', '턱', '레버'), M.clamp()):
    put(f'날개 클램프 {n} 오른쪽 (PETG)', m, 'clamp'); put(f'날개 클램프 {n} 왼쪽 (PETG)', M.mir(m), 'clamp')
import rootconn as RC      # 12-20 날개 뿌리 자동 커넥터 (몸통 = 암 + 꽂이, 날개 = 수 + 꽂이), 좌우
for s_, f_ in (('오른쪽', lambda m: m), ('왼쪽', M.mir)):
    for n_, m_ in (('커넥터 꽂이 몸통', RC.holder_body()), ('커넥터 JX-9 암 (몸통)', RC.female()), ('커넥터 꽂이 날개', RC.holder_wing()), ('커넥터 JX-9 수 (날개)', RC.male())): put(f'{n_} {s_}', f_(m_), 'conn')
for f in sorted(V3.glob('*.stl')):
    if f.name[:3] in ('10_', '11_', '12_', '13_', '14_', '15_', '16_', '17_'): put(f.stem.split('_', 1)[1].replace('_x0.75', '').replace('_', ' '), trimesh.load(f), 'tail')
X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']
MOT_D, MOT_H, PROP_D = 55.6, 33.9, 18*25.4      # 12-19: MN501-S KV360 (T-Motor 도면 Ø55.6 x 33.9) + P18x6.1 (457 mm). 예전 Ø35 x 29.5 + 13 in (330)
TR_D, TR_L = 43.0, 32.0                         # 트랙터 AT3520 Long Shaft KV550: Ø43 (제조사), 길이는 페이지 모터 칸 32 mm (실물 몸통 길이 재기, 축 포함 65 mm 라는 값은 확인 필요). 예전 AT2814 Ø35
put(f"카본 스파 Ø20 x {2*p['sparEnd']:.0f}", tube((X, -p['sparEnd'], Z), (X, p['sparEnd'], Z), 20), 'carbon')
for s in (1, -1):
    put(f'바깥 스파 Ø12 {"오른쪽" if s > 0 else "왼쪽"}', tube(p['oA'][:1]+[s*p['oA'][1]]+p['oA'][2:], p['oB'][:1]+[s*p['oB'][1]]+p['oB'][2:], 12), 'carbon')
    for q_, k_ in (('앞', 0), ('뒤', 1)):
        sd_ = '오른쪽' if s > 0 else '왼쪽'; (a_, b_), (c_, d_) = FO.tubes(p, k_); f_ = lambda m: m if s > 0 else M.mir(m)
        put(f'붐 짧은 관 {sd_} {q_} ({b_-a_:.0f} mm)', tube((a_, s*Y, BZ), (b_, s*Y, BZ), 25), 'carbon'); put(f'붐 바깥 관 {sd_} {q_} ({d_-c_:.0f} mm)', tube((c_, s*Y, BZ), (d_, s*Y, BZ), 25), 'carbon', (s, k_))
        put(f'접이 관절 안쪽 {sd_} {q_}', f_(FO.still(p, k_)), 'joint'); put(f'접이 관절 바깥쪽 {sd_} {q_}', f_(FO.half(p, k_)), 'joint', (s, k_)); put(f'접이 관절 잠금 고리 {sd_} {q_}', f_(FO.ring(p, k_)), 'joint', (s, k_))
    for k, lx in enumerate(p['liftX']):
        put(f'리프트 모터 MN501-S {"오른쪽" if s > 0 else "왼쪽"} {"앞" if k == 0 else "뒤"}', tube((lx, s*Y, BZ+12.5), (lx, s*Y, BZ+12.5+MOT_H), MOT_D), 'motor', (s, k))
        put(f'리프트 프롭 18인치 {"오른쪽" if s > 0 else "왼쪽"} {"앞" if k == 0 else "뒤"}', tube((lx, s*Y, BZ+16.5+MOT_H), (lx, s*Y, BZ+17.5+MOT_H), PROP_D), 'prop', (s, k))
fs = trimesh.load(next(V3.glob('15_*'))).section(plane_origin=[p['tail']['x1T']-20, 0, 0], plane_normal=[1, 0, 0])   # 꼬리관 높이 = 페어링 관 구멍 가운데 (trZ 는 프롭 축이라 틀림)
hz = min(fs.discrete, key=lambda l: np.ptp(l[:, 1]))[:, 2]; tz = (hz.min()+hz.max())/2; print('꼬리관 z', round(tz, 2))
put('꼬리관 Ø22', tube((p['L']-p['tbIn'], 0, tz), (p['tail']['x1T'], 0, tz), 22), 'carbon')
# 꼬리 관·힌지 봉 (11·13 STL 의 구멍을 잰 자리: 수평 Ø8.4 구멍 y ±25~187 + 페어링 관통, 수직 Ø10.4 구멍 z 132~250, 힌지 Ø3.3)
TL = p['tail']; put('수평꼬리 카본관 Ø8', tube((TL['spHx'], M.rods(p)['수평 꼬리 Ø8/6'][2], TL['zS']), (TL['spHx'], M.rods(p)['수평 꼬리 Ø8/6'][3], TL['zS']), 8), 'carbon')
put('수직꼬리 카본관 Ø10', tube((TL['spVx'], 0, M.rods(p)['수직 꼬리 Ø10/8'][2]), (TL['spVx'], 0, M.rods(p)['수직 꼬리 Ø10/8'][3]), 10), 'carbon')
put('엘리베이터 힌지 봉 Ø3', tube((TL['hgH'], 2.5-TL['half'], TL['zS']+.05), (TL['hgH'], TL['half']-2.5, TL['zS']+.05), 3), 'motor')
put('러더 힌지 봉 Ø3', tube((TL['hgV'], 0, 86), (TL['hgV'], 0, TL['zTop']-1), 3), 'motor')
pb = M.tm(plug).bounds; pz = (pb[0][2]+pb[1][2])/2; nx = pb[0][0]; put('앞 모터 AT3520', tube((nx-2-TR_L, 0, pz), (nx-2, 0, pz), TR_D), 'motor')
import make_boom_mounts as BM
import pitot as PI
for n_, m_, g_ in BM.placed(p):
    if not n_.startswith('모터선'): put(n_, m_, g_); continue
    s, k = (1 if '오른쪽' in n_ else -1), (0 if '앞' in n_ else 1); x_ = FO.XH[k]; big = M.box(-900, x_, -900, 900, -200, 300)      # 접는 자리에서 둘로
    a_, b_ = m_^big, m_-big; mv_, st_ = (a_, b_) if k == 0 else (b_, a_); put(n_, st_, g_); put(n_+' 바깥', mv_, g_, (s, k))
raw_ = M.man(trimesh.load(next(V2.glob('02_*+Y*')))); up_, dn_ = PI.holder()
for n_, m_, g_ in PI.kit()+[('피토 꽂이 위 (PLA)', up_, 'petg'), ('피토 꽂이 아래 (PLA)', dn_, 'petg'), ('피토 칸 덮개 (PLA)', PI.cover(raw_), 'petg')]: put(n_, m_, g_)
sc.export(OUT/'scene.glb')
json.dump(dict(parts=info, pivot=[FO.pivot(p, k) for k in (0, 1)], made='scene_v3.py', src=[str(V2), str(V3)]), open(OUT/'parts.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('ok', len(info), (OUT/'scene.glb').stat().st_size//1024, 'KB')
