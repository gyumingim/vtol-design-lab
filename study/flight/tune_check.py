"""제어기 맞추기 확인 (PREREG 2절 조건만). python tune_check.py [save] -> results/tune.json, gains.json"""
import pin, sys, datetime; from sim import *
P, C, a = nominal(gains()); R = {}
def step_(L, c, a0, a1): x = (L[:, c]-a0)/(a1-a0); return dict(넘침pct=round(100*max(0, x.max()-1), 1), 오름90s=round(float(L[np.argmax(x > .9), 0]), 2), 마지막오차pct=round(100*abs(x[-1]-1), 1))
for dl, nm in ((8, '지연 20 ms'), (16, '지연 40 ms')):
    r = R[nm] = {}; k = dict(every=4, delay=dl)
    y = y0(pos=(0, 0, -10), eul=(10, 0, 0), lift=420.); L = fly(P, C, T=4, y=y, **k)[3]; r['구름 10도에서 되돌아옴'] = dict(반대넘침deg=round(-L[:, 7].min(), 1), s_2도안=round(float(L[np.where(np.abs(L[:, 7]) > 2)[0][-1], 0]), 2))
    y = y0(pos=(0, 0, -10), eul=(0, 10, 0), lift=420.); L = fly(P, C, T=4, y=y, **k)[3]; r['피치 10도에서 되돌아옴'] = dict(반대넘침deg=round(-L[:, 8].min(), 1), s_2도안=round(float(L[np.where(np.abs(L[:, 8]) > 2)[0][-1], 0]), 2))
    y = y0(pos=(0, 0, -10), eul=(0, 0, -20), lift=420.); r['요 계단 20도'] = step_(fly(P, C, T=10, y=y, **k)[3], 9, -20, 0); r['자리 계단 3 m'] = step_(fly(P, C, T=12, target=(3., 0.), **k)[3], 1, 0, 3); y = y0(pos=(0, 0, -7), lift=420.); r['높이 계단 3 m'] = step_(fly(P, C, T=10, y=y, **k)[3], 3, -7, -10)
    y = y0(pos=(0, 0, -55), vel=(19.17, 0, 0), eul=(0, 3.33, 0), front=1000.); y[19:21] = -2; r['순항 높이 계단 5 m'] = step_(fly(P, C, h=60., T=20, y=y, prog=(2, -1, -1, 2, 1, 0), **k)[3], 3, -55, -60)
    q = fly(P, C, h=30, T=100, prog=(0, 3, 15, 3, 1, 1), **k); r['천이 한 바퀴 (바람 없음)'] = dict(잃음=q[1][0], 높이아래=round(q[1][11], 2), 높이위=round(q[1][12], 2), 받음각최대=round(q[1][13], 1), 모터최대몫=round(q[1][14], 2), 리프트줄이기시작kmh=round(q[1][15]*3.6, 1), 닿는속도=round(q[2][1], 2))
# 닫힌 고리 시간 칸 절반
q = [fly(P._replace(opt=np.array([.03, 1., 0., 1., m])), C, h=30, T=100, wind=(3, 2, 0, 1), prog=(0, 3, 15, 3, 1, 1)) for m in (1., 2.)]; d = {n: float(abs(q[0][i][j]-q[1][i][j])/max(abs(q[1][i][j]), 1e-9)) for n, i, j in (('마지막 북쪽 자리', 0, 0), ('쓴 전기', 0, 21), ('최대 기울기', 1, 2), ('받음각 최대', 1, 13), ('닿는 속도', 2, 1), ('땅 반력 최대', 2, 14), ('발 최대 힘', 2, 23), ('눌림', 2, 31))}; R['시간 칸 절반 상대 차이'] = d; R['시간 칸 합격'] = max(d.values()) < .01
print(json.dumps(R, ensure_ascii=False, indent=0, default=float))
if 'save' in sys.argv: (H/'gains.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻='맞춘 이득 (PREREG 2절). 시험 때 안 고침', gains={**GN, **(gains() or {})}), ensure_ascii=False, indent=1), encoding='utf8'); (H/'results/tune.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), aero=a['sha'], 결과=R), ensure_ascii=False, indent=1, default=float), encoding='utf8')
