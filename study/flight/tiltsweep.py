"""정적 풀이 (제어기 없음, 일정한 바람): 기울임 0~8도 x 바람 12방향 x 큰 각 요·옆힘 계수 배율 3개 x 요 상한 80/90 %. python tiltsweep.py -> results/tiltsweep.json"""
import pin, sys, datetime; from tests import plant_; from sim import *; import trim as TR, multiprocessing as mp
AN = tuple(range(0, 360, 30)); CN = {'가운데': 1., '아래 끝': .71, '위 끝': 1.37}
def job(a): t, kw, dy, V = a; P = plant_(tilt=t, **kw); r = {g: TR.limit(P, g+180, V=V, vmax=16., dy=dy) for g in AN}; s = TR.solve(P, np.zeros(3))[0]; m, h = TR.margin(P, s, dy=dy); return {g: round(v[0]*3.6, 1) for g, v in r.items()}, {g: v[1] for g, v in r.items()}, round(min(m), 2), round(h, 3)
if __name__ == '__main__':
    A = [(float(t), dict(cn90=c), dy, 23., n) for n, c in CN.items() for dy in (None, .9) for t in range(9)]
    A += [(float(t), dict(cn90=1., payload=.32), dy, 21.5, '가운데, 짐 320 g, 21.5 V') for dy in (None, .9) for t in (0, 3, 4, 5, 6, 8)]
    A += [(float(t), dict(cn90=c, cm90=m, cl90=l), None, 23., f'{n}, Cm {m:+}, Cl {l:+}') for t in (0, 4, 5, 6) for n, c in (('가운데', 1.), ('위 끝', 1.37)) for m in (-.05, .05) for l in (-.015, .015)]
    with mp.Pool(2) as p: r = p.map(job, [x[:4] for x in A], chunksize=2)
    a = load_aero(); R = [dict(경우=x[4], 기울임=x[0], 요상한=x[2] or .8, 가장약한kmh=min(q[0].values()), 옆바람60_120kmh=min(q[0][g] for g in (60, 90, 120, 240, 270, 300)), 방향별kmh=q[0], 걸린것=q[1], 요여유Nm=q[2], 호버모터몫=q[3]) for x, q in zip(A, r)]
    for x in R: print(x['경우'], x['기울임'], x['요상한'], '최소', x['가장약한kmh'], list(x['방향별kmh'].values()), x['요여유Nm'], x['호버모터몫'])
    (H/'results/tiltsweep.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=a['sha'], 판=a['ver'][:3], 뜻='방향 = 불어 오는 쪽. 57.6 = 시험한 끝', 표=R), ensure_ascii=False, indent=1), encoding='utf8')
