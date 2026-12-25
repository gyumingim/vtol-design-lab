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
put('코 모터받침 플러그 (PETG)', plug.translate([p['plugDX'], 0, 0]), 'petg')      # 12-25: 플러그 좌표는 코끝 x 0 이 아니라 몸통보다 63.75 뒤 → 제자리로
import avionics as AV, tail_cover as TCV; put('배터리 윗뚜껑', AV.lid_cut(M.battery_lid(p, V2)), 'lid'); mg1_, mg2_ = M.magnets(p); put('윗뚜껑 자석 (뚜껑 쪽)', mg1_, 'lid'); put('윗뚜껑 자석 (몸통 쪽)', mg2_, 'motor')      # 12-23
for n_, m_ in zip(('앞', '뒤'), M.strap_legs(p)): put(f'배터리 끈 다리 {n_}', m_, 'body')
for n_, m_ in zip(('받침', '꽂는 판'), M.battery_stop(p)): put(f'배터리 뒤 멈춤 {n_}', m_, 'clamp')      # 12-24
for n_, m_ in AV.parts(p, M.add(*FP), M.add(*COL)).items(): put(n_.split('_', 1)[1].replace('_', ' '), m_, 'clamp')      # 12-25 비행 제어기·폰 받침
for n_, (m_, g_, _) in AV.boxes().items(): g_ and put(n_, m_, 'motor')
for n_, m_ in AV.leads().items(): put(n_, m_, 'wire')
put('AS150U 배터리 쪽 암 (뒤로 뽑음)', AV.bcon('F')-AV.bcon('M'), 'motor'); put('AS150U 기체 쪽 수 (벨크로 고정)', AV.bcon('M'), 'motor')
for n_, m_ in zip(('거리 센서 TFmini-S', '거리 센서 꽂이'), AV.rangef(M.man(trimesh.load(next(V2.glob('02_*+Y*')))))): put(n_, m_, 'motor' if '꽂이' not in n_ else 'clamp')
for n_, m_ in TCV.parts().items(): put(n_.split('_', 1)[1].replace('_', ' '), m_, 'cover')      # 선택 부품: 따로 켜고 끔
put('날개 오른쪽', trimesh.load(next(V3.glob('02_날개_오른쪽*'))), 'wing')
put('날개 왼쪽', trimesh.load(next(V3.glob('02_날개_왼쪽*'))), 'wing')
import surf as SF; ail_ = M.add(*M.aileron(M.SRC)); put('에일러론 오른쪽', ail_, 'wing'); put('에일러론 왼쪽', M.mir(ail_), 'wing'); cw_ = SF.wing_bay()[1]; put('에일러론 서보 뚜껑 오른쪽', cw_, 'clamp'); put('에일러론 서보 뚜껑 왼쪽', M.mir(cw_), 'clamp')      # 12-25 새 조종면
for s_, sd_ in ((1, '오른쪽'), (-1, '왼쪽')): put(f'V 꼬리 서보 뚜껑 {sd_}', __import__('vtail').place(SF.tail_bay()[1], s_), 'clamp')
put('붐 허브 오른쪽 (PLA 100 %)', D['block'], 'petg'); put('붐 허브 왼쪽 (PLA 100 %)', M.mir(D['block']), 'petg')
for n, m in zip(('받침', '턱', '레버'), M.clamp()):
    put(f'날개 클램프 {n} 오른쪽 (PETG)', m, 'clamp'); put(f'날개 클램프 {n} 왼쪽 (PETG)', M.mir(m), 'clamp')
import rootconn as RC      # 12-20 날개 뿌리 자동 커넥터 (몸통 = 암 + 꽂이, 날개 = 수 + 꽂이), 좌우
for s_, f_ in (('오른쪽', lambda m: m), ('왼쪽', M.mir)):
    for n_, m_ in (('커넥터 꽂이 몸통', RC.holder_body()), ('커넥터 JX-9 암 (몸통)', RC.female()), ('커넥터 꽂이 날개', RC.holder_wing()), ('커넥터 JX-9 수 (날개)', RC.male())): put(f'{n_} {s_}', f_(m_), 'conn')
for f in sorted(V3.glob('*.stl')):
    if f.name[:3] == '10_': put(f.stem.split('_', 1)[1].replace('_x0.75', '').replace('_', ' '), trimesh.load(f), 'tail')
import vtail as VTL      # 12-23 V 꼬리: 비행기 자리 그대로 (가운데 블록 + 판 고정·러더베이터 뿌리/끝 조각)
for n_, m_ in VTL.parts().items(): put(n_, m_, 'tail')
for s_, sd_ in ((1, '오른쪽'), (-1, '왼쪽')):
    for n_, m_ in VTL.hard(s_).items(): put(f'{n_} {sd_}', m_, 'motor' if '힌지' in n_ else 'carbon')
    V_ = VTL.VT; us_, ws_ = VTL.XL+V_['scr'][0], V_['sJ']+V_['scr'][1]; vs_ = VTL.half(us_)      # 접시머리 나사 (판 밑면 → 블록 혀 인서트)
    put(f'V 판 나사 M3×12 {sd_} (그림)', tube(VTL.at(s_, us_, vs_, ws_), VTL.at(s_, us_, vs_-12, ws_), 3), 'motor')
put('이음 2-3 맞춤 봉 카본 Ø4×29 ×2', M.j23_rods(4.0, (M.J23['hx'][0]+.75, M.J23['hx'][1]-.75)), 'carbon')
import legs_place as LP; lgI = {}      # 12-24 다리·타공판·레일 (사용자: "다리가 없네"): 자리 = 페이지 그림 코드
for n_, m_ in LP.placed(lgI): put(n_, m_, 'pay' if n_ == '짐판' else 'carbon' if '가로대' in n_ or '다리 관' in n_ else 'leg')
import legs2 as L2
for k_, d_ in L2.KO.items():
    if k_ not in L2.LEG: continue
    for s_ in (1, -1):
        e_ = f'{d_} {L2.KO[s_]}'; put('다리 고정 나사 M3×20 ×2 '+e_, L2.screws(k_, s_), 'motor'); put('다리 발캡 38 '+e_, L2.rubber(k_, s_), 'leg'); put('다리 스프링 '+e_, L2.spring(k_, s_), 'sus'); put('다리 멈춤 볼트 M3×80 '+e_, L2.stopbolt(k_, s_), 'motor'); put('다리 O링 '+e_, L2.oring(k_, s_), 'rub')
put('짐 자리 (빈 곳, 바닥에서 30 mm 위까지)', L2.free(), 'free')
X, Z, Y, BZ = p['sparX'], p['sparZ'], p['boomY'], p['boomZ']
MOT_D, MOT_H, PROP_D = 55.6, 33.9, 18*25.4      # 12-19: MN501-S KV360 (T-Motor 도면 Ø55.6 x 33.9) + P18x6.1 (457 mm). 예전 Ø35 x 29.5 + 13 in (330)

put(f"카본 스파 Ø20 x {2*p['sparEnd']:.0f}", tube((X, -p['sparEnd'], Z), (X, p['sparEnd'], Z), 20), 'carbon')
put('스파 속 보강관 Ø18/14 × 500 (붙임)', tube((X, -M.SPAR_IN['L']/2, Z), (X, M.SPAR_IN['L']/2, Z), M.SPAR_IN['D']), 'carbon')
put('스파 속 심관 Ø14/10 × 240 (붙임)', tube((X, -M.SPAR_CORE['L']/2, Z), (X, M.SPAR_CORE['L']/2, Z), M.SPAR_CORE['D']), 'carbon')
OX_ = M._outer(M.SRC)      # 12-24 뒤 뚜껑 나사 (접시 M3x8 10개)
for i_, (x_, y_) in enumerate((x_, s_*y_) for x_, y_ in M.HATCH['scr'] for s_ in (1, -1)): z_ = M._ztop(OX_, x_, y_); put(f'뒤 뚜껑 나사 접시 M3×8 {i_+1}', M.add(M.cyl((x_, y_, z_-8), (x_, y_, z_-.05), 3), M.m3.Manifold.cylinder(1.6, 1.5, 3, 32).translate([x_, y_, z_-1.65])), 'motor')
for s in (1, -1):
    put(f'바깥 스파 Ø14 {"오른쪽" if s > 0 else "왼쪽"}', tube(p['oA'][:1]+[s*p['oA'][1]]+p['oA'][2:], p['oB'][:1]+[s*p['oB'][1]]+p['oB'][2:], p['oSparD']), 'carbon')
    for q_, k_ in (('앞', 0), ('뒤', 1)):
        sd_ = '오른쪽' if s > 0 else '왼쪽'; (a_, b_), (c_, d_) = FO.tubes(p, k_); f_ = lambda m: m if s > 0 else M.mir(m)
        put(f'붐 짧은 관 {sd_} {q_} ({b_-a_:.0f} mm)', tube((a_, s*Y, BZ), (b_, s*Y, BZ), 25), 'carbon'); put(f'붐 바깥 관 {sd_} {q_} ({d_-c_:.0f} mm)', tube((c_, s*Y, BZ), (d_, s*Y, BZ), 25), 'carbon', (s, k_))
        put(f'접이 관절 안쪽 {sd_} {q_}', f_(FO.still(p, k_)), 'joint'); put(f'접이 관절 바깥쪽 {sd_} {q_}', f_(FO.half(p, k_)), 'joint', (s, k_)); put(f'접이 관절 잠금 고리 {sd_} {q_}', f_(FO.ring(p, k_)), 'joint', (s, k_)); put(f'접이 관절 2차 멈춤 끈 {sd_} {q_}', f_(FO.strap(p, k_)), 'rub', (s, k_))
    for k, lx in enumerate(p['liftX']):
        put(f'리프트 모터 MN501-S {"오른쪽" if s > 0 else "왼쪽"} {"앞" if k == 0 else "뒤"}', tube((lx, s*Y, BZ+12.5), (lx, s*Y, BZ+12.5+MOT_H), MOT_D), 'motor', (s, k))
        put(f'리프트 프롭 18인치 {"오른쪽" if s > 0 else "왼쪽"} {"앞" if k == 0 else "뒤"}', tube((lx, s*Y, BZ+16.5+MOT_H), (lx, s*Y, BZ+17.5+MOT_H), PROP_D), 'prop', (s, k))
tz = VTL.VT['ZT']      # 꼬리관 축 높이 (vtail.VT ZT = 페어링 시절 잰 값 46.5 그대로)
put('꼬리관 Ø22', tube((p['L']-p['tbIn'], 0, tz), (VTL.VT['x1T'], 0, tz), 22), 'carbon')
pb = M.tm(plug).bounds; pz = (pb[0][2]+pb[1][2])/2; nx = pb[0][0]
import nose_mount as NM; H_ = p['trZ']; mo_ = NM.motor(H_)      # 12-24 실물 크기 (43 mm + 축 20 mm)
put('모터 어댑터 (PETG)', NM.adapter(H_), 'petg'); put('코 연장 고리 (PLA)', NM.ring(H_, p['plugDX']), 'body')
for n_, m_ in mo_.items(): put('앞 모터 AT3520 '+n_, m_, 'motor')
for i_, m_ in enumerate(NM.screws(H_)[1]): put(f'어댑터 나사 M3×12 {i_+1}', m_, 'motor')
put('앞 프롭 10인치', tube((NM.XPROP-.5, 0, H_), (NM.XPROP+.5, 0, H_), 254), 'prop')
import make_boom_mounts as BM
import pitot as PI
for n_, m_, g_ in BM.placed(p):
    if not n_.startswith('모터선'): put(n_, m_, g_); continue
    s, k = (1 if '오른쪽' in n_ else -1), (0 if '앞' in n_ else 1); x_ = FO.XH[k]; big = M.box(-900, x_, -900, 900, -200, 300)      # 접는 자리에서 둘로
    a_, b_ = m_^big, m_-big; mv_, st_ = (a_, b_) if k == 0 else (b_, a_); put(n_, st_, g_); put(n_+' 바깥', mv_, g_, (s, k))
raw_ = M.man(trimesh.load(next(V2.glob('02_*+Y*')))); up_, dn_ = PI.holder()
for n_, m_, g_ in PI.kit()+[('피토 꽂이 위 (PLA)', up_, 'petg'), ('피토 꽂이 아래 (PLA)', dn_, 'petg'), ('피토 칸 덮개 (PLA)', PI.cover(raw_), 'petg')]: put(n_, m_, g_)
SUS_ = [dict(end=f'{L2.KO[k]} {L2.KO[s]}', ax=[L2.LEG[k]['sg']*float(np.sin(np.radians(L2.TILT))), 0., float(np.cos(np.radians(L2.TILT)))], o=[L2.LEG[k]['bar'], s*L2.FY, L2.BAR['z']], uc=L2.SUS['uc'], L=L2.SPR['L'], st=L2.SUS['st']) for k in L2.LEG for s in (1, -1)]      # 서스펜션 눌리는 모습 (index.html)
sc.export(OUT/'scene.glb')
json.dump(dict(parts=info, pivot=[FO.pivot(p, k) for k in (0, 1)], ground=round(lgI['zg'], 2), sus=SUS_, made='scene_v3.py', src=[V2.name, V3.name]), open(OUT/'parts.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('ok', len(info), (OUT/'scene.glb').stat().st_size//1024, 'KB')
