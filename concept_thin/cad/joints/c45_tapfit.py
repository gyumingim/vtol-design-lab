"""앞발 두드리기 기록 (phyphox 자이로 CSV: 시간 s, x, y, z) 에서 C45 감쇠를 곡선 맞춤으로 읽음. 눈으로 봉우리를 읽지 않음.
한 번 칠 때마다: 친 뒤 5 ms 부터 0.25 s 를 잘라 느린 흔들림 (날개, 배) 은 6차 곡선으로 같이 맞추고, 줄어드는 사인 1~3 개를 최소제곱으로 맞춰 45~120 Hz 에서 가장 큰 것의 Hz 와 감쇠를 냄.
못 읽음 = 1초 400점 아래, 맞춤이 90 % 를 설명 못 함, 비슷하게 큰 떨림이 10 Hz 안에 둘, 감쇠의 어림 오차가 0.3 % 넘음. 합격 = 감쇠 - 2 x 오차 >= 2.6 %.
python c45_tapfit.py 기록.csv   /   python c45_tapfit.py test  (만든 신호로 시험)"""
import sys, numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks
def one(t, y, n=3):
    fs = 1/np.median(np.diff(t)); t = t-t[0]; f = np.fft.rfftfreq(8*len(y), 1/fs); Y = np.abs(np.fft.rfft((y-y.mean())*np.hanning(2*len(y))[len(y):], 8*len(y))); k = find_peaks(np.where((f > 30) & (f < min(180, .45*fs)), Y, 0))[0]; k = k[np.argsort(-Y[k])]; best = None
    for m in range(1, n+1):
        if len(k) < m: break
        def basis(p): return np.concatenate([np.stack([np.exp(-z*2*np.pi*g*t)*np.cos(2*np.pi*g*t), np.exp(-z*2*np.pi*g*t)*np.sin(2*np.pi*g*t)], 1) for g, z in p.reshape(-1, 2)]+[np.polynomial.legendre.legvander(2*t/t[-1]-1, 6)], 1)
        def res(p): B = basis(p); c = np.linalg.lstsq(B, y, rcond=None)[0]; return B@c-y
        for z0 in (.01, .04):
            r = least_squares(res, np.c_[f[k[:m]], np.full(m, z0)].ravel(), bounds=(np.tile([25, .0005], m), np.tile([.49*fs, .3], m)), x_scale=np.tile([5, .01], m)); q = len(y); s2 = 2*r.cost/max(q-4*m-7, 1); bic = q*np.log(2*r.cost/q+1e-30)+(4*m+7)*np.log(q)
            if best is None or bic < best[0]-6: best = (bic, r, s2, basis)
    if best is None: return None
    _, r, s2, basis = best; p = r.x.reshape(-1, 2); c = np.linalg.lstsq(basis(r.x), y, rcond=None)[0][:2*len(p)].reshape(-1, 2); a = np.hypot(*c.T); e = np.sqrt(np.diag(np.linalg.pinv(r.jac.T@r.jac))*s2)[1::2]; ok = 1-2*r.cost/((y-y.mean())**2).sum(); j = [i for i in np.argsort(-a) if 45 <= p[i, 0] <= 120]
    if not j: return dict(왜='45~120 Hz 에 봉우리 없음')
    i = j[0]; near = [q for q in j[1:] if abs(p[q, 0]-p[i, 0]) < 10 and a[q] > .3*a[i]]; why = '1초 점이 모자람' if fs < 390 else '맞춤이 나쁨' if ok < .9 else '두 떨림이 섞임' if near else '오차가 큼' if e[i] > .003 else ''
    return dict(Hz=round(p[i, 0], 1), 감쇠=round(100*p[i, 1], 2), 오차=round(100*e[i], 2), 맞음=round(ok, 3), fs=round(fs), 왜=why, 합격=not why and p[i, 1]-2*e[i] >= .026)
def taps(t, G):
    g = np.linalg.norm(G-np.median(G, 0), axis=1); fs = 1/np.median(np.diff(t)); k = find_peaks(g, height=.4*g.max(), distance=int(.7*fs))[0]; O = []
    for i in k: s = slice(i+max(1, int(.005*fs)), i+int(.25*fs)); w = G[s]; O.append(one(t[s], w[:, w.std(0).argmax()]) if len(w) > 40 else None)
    return O
def test():
    rng = np.random.default_rng(1)
    for fs in (200, 400, 500):
        for noise in (.02, .1):
            E, bad, false = [], 0, 0
            for _ in range(60):
                g, z = rng.uniform(58, 98), rng.uniform(.01, .05); t = np.arange(int(.25*fs))/fs+rng.uniform(0, 1/fs); y = np.exp(-z*2*np.pi*g*t)*np.cos(2*np.pi*g*t+rng.uniform(0, 6))+.4*np.exp(-.03*2*np.pi*9*t)*np.cos(2*np.pi*9*t+1)+.3*np.exp(-.03*2*np.pi*150*t)*np.cos(2*np.pi*150*t+2)+noise*rng.normal(size=len(t)); r = one(t, y)
                if not r or r.get('왜') and fs >= 390: bad += 1; continue
                if 'Hz' in r: E.append(r['감쇠']-100*z); false += bool(r['합격'] and z < .026)
            print(f'{fs} Hz, 잡음 {noise}: 못 읽음 {bad}/60, 감쇠 오차 % 중간 {np.median(np.abs(E or [np.nan])):.2f} 95 % {np.quantile(np.abs(E or [np.nan]), .95):.2f}, 잘못 합격 {false}')
if __name__ == '__main__':
    if sys.argv[1] == 'test': test()
    else:
        d = np.genfromtxt(sys.argv[1], delimiter=',', skip_header=1)[:, :4]; O = taps(d[:, 0], d[:, 1:]); [print(q) for q in O]; print('합격' if len(O) >= 6 and all(q and q.get('합격') for q in O) else '합격 아님 (여섯 번 모두 합격이어야 함)')
