"""몸통 속 온도, 호버 5분, 바깥 35도 (덩어리 다섯 개를 시간으로 적분) -> out/heat_in.json.  python heat_in.py
어림: 바람 통로로 드는 바람 0, 햇볕 안 셈, 덮개 틈으로 새는 것도 안 셈. 저항, 열 전달 값은 가정 (잰 값 아님)"""
import json, datetime, pathlib, numpy as np
H = pathlib.Path(__file__).resolve().parent; L = json.load(open(H.parents[1]/'layout.json', encoding='utf8')); I = L['currents']['hover']; T0 = 35.; o = {}
def run(rb, pel, hi=6., ho=12., t=300, I=I):
    """rb = 배터리 속 저항 옴, pel = 보드·BEC·수신기 열 W, hi/ho = 속/겉 열 전달 W/m2K"""
    rw = .004; q = [I*I*rb, pel, I*I*rw]      # 배터리, 전장, 굵은 선·플러그·전원 보드 (4 mOhm 가정)
    #      배터리  전장+선  껍질(PLA)  C45  받침 B5
    C = np.array([617*1.0, 200*.6, 380*1.3, 82*1.3, 18*1.3]); A = np.array([.030, .035, .20, .020, .012]); T = np.full(5, T0)
    for _ in range(int(t)):
        a = (hi*A*T).sum()/(hi*A).sum(); f = hi*A*(a-T); f[0] += q[0]; f[1] += q[1]+q[2]; f[2] -= ho*.12*(T[2]-T0); k = 8.*.010*(T[0]-T[4]); f[0] -= k; f[4] += k; T = T+f/C      # 받침으로: 폼 5 mm 너머 8 W/m2K x 0.010 m2 (가정)
    return dict(열_W=[round(x, 1) for x in q], 배터리=round(T[0], 1), 전장_평균=round(T[1], 1), 속_공기=round(a, 1), 껍질=round(T[2], 1), C45=round(T[3], 1), 배터리_받침=round(T[4], 1))
for n, k in (('보통 (배터리 15 mOhm, 전장 6 W)', dict(rb=.015, pel=6)), ('나쁜 쪽 (낡은 배터리 25 mOhm, 전장 10 W, 속 열 전달 4)', dict(rb=.025, pel=10, hi=4.)), ('나쁜 쪽, 10분', dict(rb=.025, pel=10, hi=4., t=600))): o[n] = run(**k); print(n, o[n])
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), I=I, res=o), open(H/'out/heat_in.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
