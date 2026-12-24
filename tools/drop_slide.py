"""미끄러지며·기울어 닿는 착지를 시간에 따라 풀어 가운데 스파 (안쪽 Ø20/18 + 속관) 응력을 봄. python tools/drop_slide.py [빠르게] -> results_2m/drop_slide.json
모델 = fea_global.drop_sus (온 기체 보 모델, 휘는 모드 60개, 발마다 스프링·마찰). 정적으로 15.6 g 를 통째로 거는 것과 달리 다리 스프링이 실제로 주는 힘만 들어감.
가정: 날개 양력 0, 발 마찰 = mu x 누르는 힘, 다리는 옆으로 단단함 (나쁜 쪽), 다 눌린 뒤 400 N/mm (추정), 감쇠 3 % (추정), 카본 200 MPa (가정)."""
import sys, json, datetime, time
import fea_global as F, fea_core as C, legs2 as L
OPT = {'지금 (속관 Ø18/14 × 500)': (0., 10., 250.), '속관 그대로 + 그 속 Ø14/10 관 × 240': (120., 10., 250.), '속관 그대로 + 그 속 꽉 찬 Ø14 봉 × 240': (120., 0., 250.), '속관 634 로 길게': (0., 10., 317.), '속관 634 로 길게 + 그 속 Ø14/10 관 × 240': (120., 10., 317.), '속관 634 로 길게 + 그 속 Ø14/10 관 × 360': (180., 10., 317.)}      # 속 관 반길이, 안지름, 속관 반길이
g_ = lambda D, d, L: F.pipe(D, d)['A']*L*1.6e-3
def run(opts=None, sp=(1.0, 1.39, 2.0, 2.13)):
    o = {}
    for nm in opts or OPT:
        F.CORE.update(half=OPT[nm][0], d=OPT[nm][1]); F.SLEEVE['half'] = OPT[nm][2]; f, _ = F.model(); M = F.masses(f); r = o[nm] = {}
        for v in sp:
            for mu in (.2, .4, .7):
                for way, sv, ro, pi in (('곧게', None, 0, 0), ('옆으로', (0, 1), 0, 0), ('앞으로', (-1, 0), 0, 0), ('뒤로', (1, 0), 0, 0), ('옆으로, 5도 기울어 한쪽 먼저', (0, 1), 5, 0), ('옆으로, 5도 기울어 반대쪽 먼저', (0, 1), -5, 0), ('앞으로, 뒤가 5도 먼저', (-1, 0), 0, 5)):
                    if (sv is None) != (mu == .2): continue
                    for pay in (0, .3):
                        if v > 1.39 and pay and ro+pi: continue
                        mm = 0. if sv is None else mu; q = F.drop_sus(f, M+[(('f', 235), (202.5, 0, -22.), pay)] if pay else M, v, L.suscurve(mm, .2, 8.), T=.3 if ro or pi else .22, slide=tuple(3.*a for a in sv) if sv else None, mu=mm, roll=ro, pitch=pi)
                        r[f'{v*3.6:.1f} km/h {way}'+('' if sv is None else f', 마찰 {mu}')+(', 짐 300 g' if pay else '')] = {a: b for a, b in q.items() if a != '관'} | {'스파': q['관']['안쪽 스파 Ø20/18'], '바깥 스파·봉': {a: b for a, b in q['관'].items() if '안쪽' not in a and ('스파' in a or '봉' in a)}}
        for v in sp: k = f'{v*3.6:.1f} km/h'; a = {x: y['스파안전율'] for x, y in r.items() if x.startswith(k)}; w = min(a, key=a.get); print(nm, '| 가장 낮은', w, a[w], '| 곧게', a[k+' 곧게'], flush=True)
    F.CORE.update(half=0., d=0.); F.SLEEVE['half'] = 250.; return o
if __name__ == '__main__':
    t = time.time(); o = run()
    json.dump(C.clean(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=F.P['git'], 재현='python tools/fea_geom.py; python tools/drop_slide.py', 뜻=__doc__, 옆_빠르기='3 m/s (10.8 km/h, 닿는 동안 계속 미끄러짐 = 나쁜 쪽)', 보강={k: dict(속_관_길이=2*a, 속_관_안지름=b, 바깥지름=F.CORE['D'], 속관_길이=2*c, 더하는_무게g=round(g_(F.CORE['D'], b, 2*a)+g_(F.SLEEVE['D'], F.SLEEVE['d'], 2*c-500), 1)) for k, (a, b, c) in OPT.items()}, 결과=o)), open(C.ROOT/'results_2m/drop_slide.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print('초', round(time.time()-t))
