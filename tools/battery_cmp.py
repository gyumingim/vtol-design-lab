"""12-25 배터리 두 가지 비교 (6S 5000 710 g / 6S 6000 809 g): 붐 앞 끝 무게추를 다시 풀고 무게·무게중심·짐·추력비·호버. python tools/battery_cmp.py [결과 json]
목표 = 나쁜 쪽 중립점 (305) 으로도 뒤 여유 (95 %) 가 옛 값 3.6 mm (0.05 까지 봐줌, 5 g 단위). 추력은 24 V 표 값 × (전압/24)² (손실을 안 뺀 낮은 쪽 셈, 추정)."""
import sys, json, copy, numpy as np, cg_2m as G, cg_v3 as C, v3_params, make_v3 as M
d = json.loads((C.ROOT/'results_2m/page_2m.json').read_text(encoding='utf8'))[0]; W = json.loads((C.ROOT/'results_2m/weights_2m.json').read_text(encoding='utf8'))['parts']; a, _ = G.old(); RO = M.rods(v3_params.read()); ln = lambda k: next(v[3]-v[2] for n, v in RO.items() if n.startswith(k))
BAT = {'5000': dict(L=157., W=44., H=43., g=710., Ah=5.), '6000': dict(L=155., W=48., H=54., g=809., Ah=6.)}; GOAL = 3.55; T80, T100 = 3276, 4644
def case(b, nose, cover=True): c = dict(outer=(14, 12, ln('바깥')), inner=ln('안쪽'), rods=12, nose=nose, noseX=-150, noseN='붐 앞 끝 무게추 ×2', bat=BAT[b], cover=cover); it = G.new(a, d, W, c); r = G.report(f'{b}, 무게추 {nose:.0f}', it, 309.2); return it, r, round(305-16.32-r['CG_5_50_95'][2], 2)
def solve(b, cover=True):
    lo, hi = 0., 400.
    for _ in range(12):
        m = (lo+hi)/2; lo, hi = (m, hi) if case(b, m, cover)[2] < GOAL else (lo, m)
    return float(np.ceil(hi/5)*5)
if __name__ == '__main__':
    import io, contextlib; R = {}
    for b, fix in (('5000', 150.), ('6000', 80.)):
        for cv in (True, False):
            with contextlib.redirect_stdout(io.StringIO()):
                n = solve(b, cv); L = {'다시 푼 무게추': n, **({'제안 무게추': fix} if cv else {})}; S = {k: case(b, v, cv) for k, v in L.items()}
            for k, (it, r, mg) in S.items():
                m = r['무게g']; key = f"{b}{'' if cv else ' (꼬리 덮개 없이)'} · {k} {L[k]:.0f} g"
                R[key] = dict(배터리=BAT[b], 무게추g=L[k], 무게g=m, CG=r['CG'], CG_5_50_95=r['CG_5_50_95'], 나쁜쪽305_뒤여유95=mg, 짐한도g=round(4*T80/1.8-34-m), 추력비80={f'{v:.1f} V/셀': round(4*T80*(v*6/24)**2/m, 2) for v in (4.0, 3.8, 3.5)}, 추력비100={f'{v:.1f} V/셀': round(4*T100*(v*6/24)**2/m, 2) for v in (4.0, 3.8, 3.5)}, 호버=r['호버']); print(key, {q: v for q, v in R[key].items() if q != '배터리'})
                if cv and k == '다시 푼 무게추': (C.ROOT/f'results_2m/_cg_{b}.json').write_text(json.dumps(dict(items=it, chosen=dict(r, 무게추g=L[k], 무게추x=-150)), ensure_ascii=False), encoding='utf8')
    import flutter as F      # 붐 끝 (앞) 이 위아래로 떠는 진동수: 허브에 단단히 물린 외팔보 + 관절 스프링 (flutter.py 와 같은 값)
    for b in BAT:
        it = json.loads((C.ROOT/f'results_2m/_cg_{b}.json').read_text(encoding='utf8'))['items']; q = [(i['m']/2e3, (i['x']-63.75)/1e3) for i in it if F.TIP.search(i['n'])]; o = {}
        for nm, L_, Lj, mt in (('앞', .326, .205, sum(m for m, x in q if x < .2)), ('뒤', .285, .192, sum(m for m, x in q if x > .2))):
            o[nm] = dict(끝무게g=round(mt*1e3), Hz={f'관절 {k} N·m/rad': round(float(np.sqrt(1/(L_**3/3/(80e9*F.Ip(25, 23)*1e-12)+Lj**2/k)/mt)/2/np.pi), 1) for k in (400, 1400, 5000)})
        R[f'붐 진동수 {b}'] = o; print('붐 진동수', b, o)
    if len(sys.argv) > 1: open(sys.argv[1], 'w', encoding='utf8').write(json.dumps(R, ensure_ascii=False, indent=1))
