"""날개 스파 손 계산 (실제 mm). (12-20 검사 반영: 마지막 묶음 = 날개 무게를 안 덜어 준 나쁜 쪽은 <날개 한쪽 kg/m> 에 0)
python tools/spar_2m.py <반폭 mm> <전체 kg> <날개 한쪽 kg/m> [안쪽 길이] [바깥 D] [바깥 d] [바깥 끝 y]
하중 = Schrenk (시위 일정: 직사각 + 타원의 평균) x n, 날개 무게만큼 덜어 줌 (붐·모터 4.0 kg 의 좌우 몫도 날개에 달려 있어 덜어 주지만 안전쪽으로 안 셈). 껍질이 받는 몫은 0 으로 봄 (안전쪽).
E 카본 70 GPa, 허용 카본 200 / 알루미늄 6061-T6 180 MPa = 페이지 값 (가정), 7075-T6 = 항복 480 / 1.5 = 320 (가정).
바깥관MPa = 봉 자리까지 관 혼자 받는다고 본 값, 봉끝 = 봉이 끝나 관 혼자 남는 곳. 관끝 = 봉이 관 끝을 벌리는 힘 (봉 100 mm 에 곧은 분포, 고리 굽힘 계수 0.09 추정)."""
import sys, json, numpy as np
Z = lambda D, d: np.pi/32*(D**4-d**4)/D; I = lambda D, d=0: np.pi/64*(D**4-d**4)
def calc(half, kg, wlin, Lin=810., D=12., d=10., yo=None, n=2.5, T=45.54, yb=352.5):
    E = Lin/2; y = np.linspace(0, half, 4001); dy = y[1]-y[0]; l = .5*(1/half+4/np.pi/half*np.sqrt(np.clip(1-(y/half)**2, 0, 1))); l /= l.sum()*dy; Wh = kg*9.80665*n/2
    q = Wh*l-wlin*9.80665*n/1000; M = np.array([np.sum(q[i:]*(y[i:]-y[i]))*dy for i in range(0, 4001, 10)])/1000; Y = y[::10]; m = lambda v: float(np.interp(v, Y, M))      # N m
    yo = yo or .85*(half-408.75)+408.75; EI = np.where(Y < E, 70e3*I(20, 18), np.where(Y < yo, 70e3*I(D, d), 3000*.05*I(28)))      # N mm2, 바깥 관 끝 뒤는 거의 무시
    k = M*1000/EI; k[Y > yo] = M[Y > yo]*1000/(3000*9000.); th = np.concatenate([[0], np.cumsum((k[1:]+k[:-1])/2*np.diff(Y))]); w = np.concatenate([[0], np.cumsum((th[1:]+th[:-1])/2*np.diff(Y))])      # 끝 쪽 I = PLA 껍질 9000 mm4 (추정)
    hov = 2*T*yb/1000      # 호버: 한쪽 모터 2개 100 %, 가운데 고정
    r = dict(n=n, 가운데Nm=m(0), 뿌리Nm=m(52.5), 이음Nm=m(E), 안쪽관MPa=m(52.5)*1e3/Z(20, 18), 바깥관MPa=m(E+4)*1e3/Z(D, d), Al봉MPa=m(E+2)*1e3/Z(d-.1, 0), 봉끝_바깥관MPa=m(E+3.75+100)*1e3/Z(D, d), 관끝_선하중Nmm=6*m(E+2)*1e3/100**2, 관끝_고리굽힘MPa=6*.09*6*m(E+2)*1e3/100**2*(D+d)/4, 바깥관끝Nm=m(yo), 끝처짐mm=float(w[-1]), 호버100_뿌리Nm=hov-2*T*52.5/1000, 호버100_안쪽관MPa=(hov-2*T*52.5/1000)*1e3/Z(20, 18))
    return {k: round(v, 1) for k, v in r.items()}
if __name__ == '__main__':
    a = [float(v) for v in sys.argv[1:]]
    for n in (1, 2.5, 3.8): print(json.dumps(calc(*a, n=n), ensure_ascii=False))
