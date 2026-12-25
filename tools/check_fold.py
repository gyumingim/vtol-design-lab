"""붐 접기 검사: 관절 자리, 0~90도 도는 길 (2도씩), 프롭 있음/없음, 접은 크기. python tools/check_fold.py [결과.json]
관절은 판매처 그림 치수의 겉모양 (실물 아님). 날개·허브·고리·꼬리는 저장된 STL."""
import sys, json, pathlib, numpy as np, trimesh, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params, fold as F, make_boom_mounts as BM, pitot as PI
V3 = M.OUT; p = v3_params.read(); D = M.design(p); bad = []; R = {}
def ok(n, c, v=''): print('OK  ' if c else 'FAIL', n, v); R[n] = [bool(c), str(v)]; c or bad.append(n)
ld = lambda g: M.man(trimesh.load(next(iter(sorted(V3.glob(g)))))); Y, BZ = p['boomY'], p['boomZ']
wing = ld('02_날개_오른쪽*'); kit = M.add(*[m for _, m, _ in PI.kit()], *PI.holder(), *__import__('avionics').rangef(M.man(trimesh.load(next(M.SRC.glob('02_*+Y*')))))); FP = M.fuselage(p, M.SRC)[0]; body = M.add(*FP)
import vtail as VTL; VTP = VTL.parts(); tail = M.add(*VTP.values()); ctr = VTP['V 꼬리 가운데 블록']      # 12-23 V 꼬리 (설계 도형, 비행기 자리)
esc = M.add(BM.esc(p, 0, BM.ESC_LONG), BM.esc(p, 1, BM.ESC_LONG)); col = M.add(*D['collars'].values())
fixed = {'날개': wing, '피토관': kit, '몸통': body, '꼬리': tail, '허브·ESC·관 고리': M.add(D['block'], esc, col)}
st = M.add(*[F.still(p, k)+F.cx(p, *F.tubes(p, k)[0], 25) for k in (0, 1)])
for k in (0, 1):      # 12-25 2차 멈춤 끈
    g_ = F.J['mid']/2+F.J['deep'][1]-F.J['ring'][1]/2-.5; s_ = F.strap(p, k); n_ = min(s_.min_gap(m, 60) for m in fixed.values()); ok(f"{'앞뒤'[k]} 2차 멈춤 끈 (폭 {F.STRAP['w']:.0f}) 이 고리 뒤 관절 통 위에 앉음, 둘레 틈", g_ > F.STRAP['w'] and n_ > 5 and s_.min_gap(F.motor(p, k), 60) > 5, f'통 위 빈 길이 {g_:.1f}, 고정 부품까지 {n_:.1f}')
mv = []      # 도는 길의 틈은 60 mm 까지만 잼 (60 = 60 넘음)
for k in (0, 1):
    arm = M.add(F.cx(p, *F.tubes(p, k)[1], 25), F.half(p, k), F.motor(p, k)); q = '앞뒤'[k]
    for n, m in fixed.items():
        if '허브' in n: ok(f'{q} 관절 ↔ 허브·고리·ESC 틈 (고리 잠김)', (F.still(p, k)+F.ring(p, k)).min_gap(m, 200) > 5, round((F.still(p, k)+F.ring(p, k)).min_gap(m, 200), 1))
    g = (F.still(p, k)+F.ring(p, k)+F.half(p, k)).min_gap(wing, 300); ok(f'{q} 관절 ↔ 날개 틈 (편 채)', g > 3, round(g, 1))
    sl = F.ring(p, k, 36); ok(f'{q} 잠금 고리 모터 쪽으로 풀 자리 (36 mm)', sl.min_gap(wing, 300) > 5 and sl.min_gap(F.motor(p, k), 300) > 5, [round(sl.min_gap(wing, 300), 1), round(sl.min_gap(F.motor(p, k), 300), 1)])
    for label, a in (('프롭 뗌', arm+sl), ('프롭 있음 (날을 붐과 나란히)', arm+sl+F.blade(p, k))):
        worst = {}
        for deg in range(0, 91, 2):
            t = F.turn(p, k, a, deg)
            for n, m in fixed.items():
                if (v := (t^m).volume()) > 1e-3: worst[n+' 겹침'] = (deg, round(v, 1)); continue
                h = t.min_gap(m, 60); worst[n] = min(worst.get(n, (99, 0)), (round(h, 1), deg))
        ok(f'{q} 접는 길 0~90도, {label}', not any('겹침' in n for n in worst), {n: v for n, v in worst.items()})
    mv.append((arm+sl, F.blade(p, k)))
f = [F.turn(p, k, mv[k][0], 90) for k in (0, 1)]; ok('접은 앞팔 ↔ 뒤팔', f[0].min_gap(f[1], 900) > 5, round(f[0].min_gap(f[1], 900)))
d = lambda m: [round(b-a) for a, b in zip(m.bounding_box()[:3], m.bounding_box()[3:])]
unit = M.add(wing, kit, D['block'], esc, col, st); R['크기 날개 한쪽 + 팔 접음 (프롭 뗌)'] = d(unit+f[0]+f[1]); R['크기 날개 한쪽 + 팔 폄 (프롭 뗌)'] = d(unit+mv[0][0]+mv[1][0]); R['크기 날개 한쪽만'] = d(wing); R['크기 몸통+꼬리'] = d(body+tail); R['크기 몸통'] = d(body); R['크기 꼬리'] = d(tail)
TB_ = M.cyl((p['L']-p['tbIn'], 0, VTL.VT['ZT']), (VTL.VT['x1T'], 0, VTL.VT['ZT']), 22); R['크기 몸통+꼬리관+가운데 블록 (V 판 뗌, 12-23)'] = d(body+ctr+TB_)
for s_, n_ in ((1, '오른쪽'), (-1, '왼쪽')): R[f'크기 V 판 {n_} (고정판+러더베이터+관, 뗀 것)'] = sorted(d(M.add(VTP[f'V 판 {n_} 고정 뿌리'], VTP[f'V 판 {n_} 고정 끝'], VTP[f'러더베이터 {n_} 뿌리'], VTP[f'러더베이터 {n_} 끝'], *VTL.hard(s_).values()).transform(np.linalg.inv(np.r_[VTL.T(1), [[0, 0, 0, 1]]])[:3] if s_ > 0 else np.linalg.inv(np.r_[VTL.T(1), [[0, 0, 0, 1]]])[:3]@np.diag([1, -1, 1, 1]))), reverse=True)
R['크기 바깥 팔 하나'] = [d(m[0]) for m in mv]; R['접은 모터 y'] = [round(F.turn(p, k, F.motor(p, k), 90).bounding_box()[4], 1) for k in (0, 1)]
W, H = F.J['win']; Wn = 3*4.5; ok('모터선 3가닥 (Ø4.5, 나란히) 이 관절 선 창을 지남 (창 = RJX 26 도면값, 가정)', Wn < W and 4.5 < H, f'{Wn} x 4.5 < {W} x {H}'); ok('불릿 Ø6.5 가 하나씩 지남 (가정)', 6.5 < H)
r_ = F.J['pin']+4; R['접을 때 더 필요한 선'] = round(r_*2**.5, 1); R['하중'] = F.loads(p); R['관 길이'] = [[round(b-a, 1) for a, b in F.tubes(p, k)] for k in (0, 1)]
for k in R: '크기' in k and print(k, R[k])
print(R['접은 모터 y'], R['접을 때 더 필요한 선'], R['하중'], R['관 길이']); print('실패', bad); R['실패'] = bad
if len(sys.argv) > 1: json.dump(R, open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
