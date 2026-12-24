"""정적 풀이 (제어기 없음): 기울임 0~12도, 요 상한 80/90 %, 러더 도움, 요 계수 배율마다 버티는 옆바람. python tiltsweep.py [배율...] -> results/tiltsweep.json"""
import pin, sys, datetime; from tests import plant_; from sim import *; import trim as TR, multiprocessing as mp
AN = (30, 45, 60, 90, 120, 150)      # 불어 오는 방향 (좌우 대칭에 가까움)
def job(a): t, c, dy, V, pay, tf = a; P = plant_(tilt=t, tilt_fa=tf, cn90=c, payload=pay); return {g: TR.limit(P, g+180, V=V, vmax=16., dy=dy)[0]*3.6 for g in AN}
if __name__ == '__main__':
    C = [float(x) for x in sys.argv[1:]] or [1.]; A = [(t, c, dy, 23., 0., 0.) for c in C for dy in (None, .9) for t in (0., 2., 3., 4., 5., 6., 7., 8., 10., 12.)]+[(t, C[0], dy, 21.5, .32, 0.) for dy in (None, .9) for t in (0., 4., 6., 8.)]+[(t, C[0], None, 23., 0., f) for t, f in ((4., 3.), (6., 3.), (4., 5.), (0., 5.))]
    with mp.Pool(2) as p: r = p.map(job, A, chunksize=2)
    a = load_aero(); R = []
    for x, q in zip(A, r): P = plant_(tilt=x[0], tilt_fa=x[5]); s = TR.solve(P, np.zeros(3))[0]; m, h = TR.margin(P, s, dy=x[2]); R.append(dict(기울임=x[0], 앞뒤기울임=x[5], 요계수배율=x[1], 요상한=x[2] or .8, 전압=x[3], 짐=x[4], 가장약한kmh=round(min(q.values()), 1), 방향별kmh={k: round(v, 1) for k, v in q.items()}, 요여유Nm=round(min(m), 2), 호버모터몫=round(h, 3))); print(list(R[-1].values()), flush=True)
    (H/'results/tiltsweep.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=a['sha'], 판=a['ver'], 표=R), ensure_ascii=False, indent=1), encoding='utf8')
