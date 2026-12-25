"""모터 각도 오차와 정적 옆바람 한계 (제어기 없음, 일정한 바람 90·270도, 3판, 요 상한 80 %). 바깥 4개 + 앞뒤 4개 = 8개 오차의 모든 ± 조합과 고른 분포 150번. python tolsweep.py -> results/tolsweep.json"""
import pin, itertools, sys, datetime; from tests import plant_; from sim import *; import trim as TR, multiprocessing as mp
def job(a): t, e = a; P = plant_(tilt=t, terr=e); return min(TR.limit(P, g)[0] for g in (90, 270))*3.6
if __name__ == '__main__':
    R = {}; a = load_aero()
    with mp.Pool(pin.NW) as p:
        for t in (0., 4.):
            for d in (.25, .5, 1.):
                C = list(itertools.product((-d, d), repeat=8)); r = np.random.default_rng(0); U = r.uniform(-d, d, (150, 8)).tolist(); v = np.array(p.map(job, [(t, list(e)) for e in C], chunksize=8)); f = np.array(p.map(job, [(t, list(e)+[0.]*4) for e in itertools.product((-d, d), repeat=4)])); u = np.array(p.map(job, [(t, e) for e in U], chunksize=8)); k = int(v.argmin())
                R[f'{t:g}도, ±{d}도'] = dict(모든조합256_최소_최대=[round(float(v.min()), 1), round(float(v.max()), 1)], 바깥만16_최소_최대=[round(float(f.min()), 1), round(float(f.max()), 1)], 고른분포_5_50_95=np.percentile(u, (5, 50, 95)).round(1).tolist(), 가장나쁜조합=C[k]); print(f'{t:g} ±{d}', R[f'{t:g}도, ±{d}도'], flush=True)
    (H/'results/tolsweep.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=a['sha'], 뜻='km/h. 오차 순서 = 앞오른쪽 뒤왼쪽 앞왼쪽 뒤오른쪽: 바깥 4개, 앞뒤 4개', 결과=R), ensure_ascii=False, indent=1), encoding='utf8')
