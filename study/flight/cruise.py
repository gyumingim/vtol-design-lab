"""순항 균형: 속도마다 앞 모터 듀티·전류. python cruise.py -> results/cruise.json. 배터리 전압 23.0 (중간) 와 21.6 (끝)."""
import pin, datetime; from sim import *; from scipy.optimize import least_squares
def trim(P, V, Vb=23.):
    def f(x):
        y = y0(pos=(0, 0, -50), vel=(V, 0, 0), eul=(x[3], x[0], 0)); y[17] = x[2]*1000; y[18:21] = [x[4], x[1]-x[5], x[1]+x[5]]; d = deriv(P, y, np.zeros(4), 1., y[18:21].copy(), np.zeros(3), Vb, np.zeros(5), np.zeros(6), np.zeros(4), np.zeros(4)); return [d[3], d[4], d[5], d[10], d[11], d[12]]
    s = least_squares(f, [4., -2., 1., 0., 0., 0.]); x = s.x; n = x[2]*1000/2/np.pi; J = V/(n*.254); Q = np.interp(J, P.ftab[0], P.ftab[2])*P.rho*n*n*.254**5/2/np.pi; I = Q/P.fp[4]+P.fp[6]; du = (x[2]*1000*P.fp[4]+I*P.fp[5])/Vb; return dict(속도kmh=round(V*3.6, 1), 피치=round(x[0], 1), 승강타=round(x[1], 1), 구름=round(x[3], 2), 에일러론=round(x[4], 1), 러더=round(x[5], 1), 앞프롭rpm=round(60*n), 듀티=round(du, 3), 모터전류A=round(I, 1), 배터리W=round(du*Vb*I*1.05+8), 잔차=float(np.abs(s.fun).max()))
if __name__ == '__main__':
    a = load_aero(); R = {}
    for p in (0., .32):
        P = build(aero=a, payload=p)
        for vb in (23., 21.6): T = [trim(P, v/3.6, vb) for v in range(54, 104, 4)]; ok = [t for t in T if t['듀티'] <= 1 and t['잔차'] < .05 and t['모터전류A'] <= 50]; R[f'짐 {int(p*1000)} g, {vb} V'] = dict(표=T, 낼수있는가장빠른kmh=max([t['속도kmh'] for t in ok], default=None))
    (H/'results/cruise.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력=a['sha'], 결과=R), ensure_ascii=False, indent=1), encoding='utf8'); [print(k, v['낼수있는가장빠른kmh']) for k, v in R.items()]; [print(t) for t in R['짐 0 g, 23.0 V']['표']]
