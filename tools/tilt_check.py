"""리프트 모터 4개를 붐 축 둘레 (y-z 면) 로 바깥으로 기울일 때 틈·접기·붐 하중 (12-25 확인용. 형상에는 안 넣음). python tools/tilt_check.py -> results_2m/tilt_check.json
ㄱ = 모터 받침 (사는 Ø25 관 클램프) 만 관 둘레로 돌림 / ㄴ = 붐 관 전체 (접이 관절 포함) 를 돌림. 프롭 원판 = 18", 두께 12 (날 휨 여유)."""
import sys, json, math, pathlib, numpy as np, trimesh, datetime; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3 as M, fold as F, pitot as PI, vtail as V, legs2 as L, nose_mount as NM, make_boom_mounts as BM
p = v3_params.read(); O = M.OUT; ld = lambda g: M.man(trimesh.load(next(iter(sorted(O.glob(g)))))); Y, BZ = p['boomY'], p['boomZ']; ZG = -125.75
D = M.design(p); wing = ld('02_날개_오른쪽*'); FP = M.add(*M.fuselage(p, M.SRC)[0]); tail = M.add(*V.parts().values()); X0 = NM.XPROP; nose = M.cyl((X0-10, 0, p['trZ']), (X0+10, 0, p['trZ']), 254)
b = M.LEGBOX if hasattr(M, 'LEGBOX') else None; q = L.LEG; legs = M.add(*[M.add(M.cyl((k['bar'], -112, L.BAR['z']), (k['bar'], 112, L.BAR['z']), 28), *[M.cyl((k['foot'], s*L.FY, ZG), (k['foot'], s*L.FY, 5), 22) for s in (1, -1)]) for k in q.values()])      # 다리 = 관·모서리 이음보다 큰 원기둥
pit = M.add(*[m for _, m, _ in PI.kit()], *PI.holder()); esc = M.add(BM.esc(p, 0, BM.ESC_LONG), BM.esc(p, 1, BM.ESC_LONG)); col = M.add(*D['collars'].values()); fix = {'날개': wing, '몸통': FP, '다리': legs, '꼬리': tail, '앞 프롭': nose, '피토관': pit}
rot = lambda m, a: m.translate([0, -Y, -BZ]).rotate([-a, 0, 0]).translate([0, Y, BZ])      # 오른쪽: 모터 위가 +y (바깥) 로
def disc(k): x, z = p['liftX'][k], BZ+17.5+F.MOT_H; return M.cyl((x, Y, z-6), (x, Y, z+6), F.PROP)
def run(a):
    r = {}; T = [M.add(F.motor(p, k), disc(k)) for k in (0, 1)]
    for k in (0, 1):
        t = rot(disc(k), a); bb = t.bounding_box(); r['앞뒤'[k]+' 프롭 원판 틈'] = {n: (round(t.min_gap(m, 300), 1) if (t^m).volume() < 1e-3 else '겹침') for n, m in fix.items()}; r['앞뒤'[k]+' 원판'] = dict(안쪽끝y=round(bb[1], 1), 땅틈=round(bb[2]-ZG, 1), 바깥끝내려감=round(F.PROP/2*math.sin(math.radians(a)), 1))
        r['앞뒤'[k]+' 원판 ↔ 반대쪽 원판'] = round(2*bb[1], 1); arm = M.add(F.cx(p, *F.tubes(p, k)[1], 25), F.half(p, k), F.ring(p, k, 36)); mv = M.add(rot(F.motor(p, k), a)); pb = F.blade(p, k)
        for nm, u, bl in (('ㄱ 받침만', arm+mv, rot(pb, a)), ('ㄴ 관 전체', rot(arm+F.motor(p, k), a), rot(pb, a))):
            wst = {}; ax = np.array([0, 0, 1.]); st = M.add(D['block'], esc, col); fx = {'날개': wing, '몸통': FP, '피토관': pit, '허브·ESC·관 고리': st, '꼬리': tail}
            for lab, part in (('프롭 뗌', u), ('프롭 있음', u+bl)):
                w = {}
                for dg in range(0, 91, 5):
                    if nm[0] == 'ㄱ': t2 = F.turn(p, k, part, dg)
                    else: t2 = rot(F.turn(p, k, rot(part, -a), dg), a)      # 접는 축도 같이 기움
                    for n, m in fx.items():
                        g = 0. if (t2^m).volume() > 1e-3 else t2.min_gap(m, 60); w[n] = min(w.get(n, 99), round(g, 1))
                wst[lab] = w
            r['앞뒤'[k]+' 접는 길 최소 틈 '+nm] = wst
    r['접은 앞팔 ↔ 뒤팔'] = round(F.turn(p, 0, M.add(F.cx(p, *F.tubes(p, 0)[1], 25), rot(F.motor(p, 0), a)), 90).min_gap(F.turn(p, 1, M.add(F.cx(p, *F.tubes(p, 1)[1], 25), rot(F.motor(p, 1), a)), 90), 900))
    T1 = F.F100; s = math.sin(math.radians(a)); r['힘'] = dict(위로미는힘_줄어듦_퍼센트=round(100*(1-math.cos(math.radians(a))), 2), 모터하나_옆힘_100퍼센트_N=round(T1*s, 2), 모터하나_옆힘_호버_N=round(6.94*9.81/4*s, 2), 관절_옆휨_100퍼센트_Nm=[round(T1*s*F.arm(p, k)/1e3, 2) for k in (0, 1)], 관절_전체휨='그대로 (힘 크기 같음, 방향만 기움)', 추력이_붐축을_지나_비틀림_Nm=0., 착지15_6g_모터무게가_옆으로_비켜_비틀림_Nm=round(.17*9.81*15.6*(12.5+F.MOT_H/2)*s/1e3, 3), 모터_위끝_옆으로_mm=round((12.5+F.MOT_H)*s, 1))
    return r
R = {f'{a}도': run(a) for a in (0, 3, 4, 5, 6)}
(M.ROOT if hasattr(M, 'ROOT') else pathlib.Path(__file__).resolve().parent.parent).joinpath('results_2m/tilt_check.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 결과=R), ensure_ascii=False, indent=1), encoding='utf8')
for a, r in R.items(): print('\n==', a); [print('  ', k, v) for k, v in r.items()]
