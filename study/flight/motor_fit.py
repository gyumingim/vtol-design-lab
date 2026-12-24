"""리프트 모터·앞 모터 모형 맞춤. T = kT w^2, Q = kQ w^2, 정상 상태: duty*V = w/Kv + R I, Q = Kt (I - I0). python motor_fit.py -> results/motor_fit.json"""
import json, pathlib, functools, numpy as np; from scipy.optimize import least_squares
H = pathlib.Path(__file__).resolve().parent; G = 9.80665; RHO0 = 1.225
@functools.lru_cache(None)
def fit():
    J = json.loads((H/'inputs/mn501s_kv360_p18x61.json').read_text(encoding='utf8')); A = np.array(J['rows'], float); w = A[:, 5]*2*np.pi/60; T = A[:, 2]/1e3*G; V = A[:, 1]; d = A[:, 0]/100
    kT = float((T*w**2).sum()/(w**4).sum()); qt = 0.90/(4.644*G); kQ = kT*qt; Kt = 60/(2*np.pi*360)
    f = lambda p: (d*V-(kQ*w**2/Kt+p[1])*p[0]-w*Kt)/V      # 전압 균형
    s = least_squares(f, [.16, 1.4], bounds=([.02, .5], [.5, 6]), loss='soft_l1', f_scale=.02); R, I0 = map(float, s.x)
    # 모형으로 되짚은 추력
    out = []
    for i in range(len(w)):
        a, b, c = R*kQ/Kt, Kt, R*I0-d[i]*V[i]; wm = (-b+np.sqrt(b*b-4*a*c))/2/a; out.append(kT*wm**2/T[i]-1)
    return dict(kT=kT, kQ=kQ, QT_m=qt, Kt=Kt, R=R, I0=I0, 추력오차pct=dict(zip(A[:, 0].astype(int).tolist(), np.round(100*np.array(out), 1).tolist())), 전기W_표=[T.tolist(), A[:, 6].tolist()], kT_각행=(T/w**2).tolist())
if __name__ == '__main__':
    r = fit(); (H/'results/motor_fit.json').write_text(json.dumps(r, ensure_ascii=False, indent=1), encoding='utf8'); print({k: v for k, v in r.items() if k not in ('전기W_표', 'kT_각행')})
