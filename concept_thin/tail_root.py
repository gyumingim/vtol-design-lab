"""꼬리관 뿌리 (C45) 가 물러질 때의 꼬리 떨림. flutter.py 의 tail() 을 그대로 쓰고 뿌리 스프링만 바꿈. 계산만, 잰 것 없음.
python cad/runjob.py 15 tail_root.py scan [표본]                      굽힘·비틀림 스프링을 훑어 120 km/h 를 지키는 가장 작은 값
python cad/runjob.py 15 tail_root.py case 이름 굽힘 비틀림 [표본]      joints 가 준 값 (꼬리관이 옆판에 견줘 도는 스프링, N·m/rad: 굽힘 = 피치, 비틀림 = 관 축 둘레)
러더 스프링은 땅 검사 (1.6 mm) 를 통과한 1.5 N·m/rad 위만. 틈 (유격) 이 있으면 작게 떨 때 스프링이 0 에 가까우므로 scan 의 아주 작은 값도 봄."""
import sys, json, datetime, numpy as np, flutter as T
R = dict(T.TR, 러더스프링=(1.5, 4.)); OUT = T.H_/'tail_root.json'
def one(kb, kt, n): return {bc: (lambda o: dict(o['flutter_kmh'], diverge=o['diverge_kmh']['min'], below_120=o['below_120'], Hz=[q[1] for q in o['Hz'][:3]], fHz=o['flutter_Hz']))(T.summ(T.tail, R, n, fix={k: v for k, v in (('몸통굽힘스프링', kb), ('몸통비틀림스프링', kt)) if v}, bc=bc)) for bc in ('대칭', '반대칭')}
if __name__ == '__main__':
    a = sys.argv[1:]; O = json.load(open(OUT, encoding='utf8')) if OUT.exists() else {}
    if a[0] == 'scan':
        n = int(a[1]) if len(a) > 1 else 100; Q = [('지금 범위', None, None)]+[(f'굽힘 {k}', k, None) for k in (20, 100, 300, 600, 1000, 1500)]+[(f'비틀림 {k}', None, k) for k in (5, 20, 50, 100, 200, 300)]+[(f'둘 다 {b}/{t}', b, t) for b, t in ((20, 5), (300, 50), (1000, 200))]
    else: n = int(a[4]) if len(a) > 4 else 150; Q = [(a[1], float(a[2]), float(a[3]))]
    for nm, kb, kt in Q: O[nm] = dict(bend=kb, twist=kt, n=n, made=datetime.datetime.now().isoformat(timespec='seconds'), **one(kb, kt, n)); print(nm, O[nm], flush=True); json.dump(O, open(OUT, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
