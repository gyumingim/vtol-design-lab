"""사후 추가: 다리 폭마다 옆으로 밀리며 닿을 때 넘어지기 시작하는 속도 (바람·제어 없음, 추력 0). python tip.py -> results/tip.json"""
import pin, sys; from landing import *
AE = load_aero()
def tips(P, v, vs, ax, ro):
    s = vs if ax == '옆' else 0.; f = {'앞': vs, '뒤': -vs}.get(ax, 0.); y = y0(eul=((ro if ax == '옆' else 0), (-ro if ax == '앞' else ro if ax == '뒤' else 0), 0)); R = rotm(y[6:10]); y[2] = -max((R@q)[2] for q in P.feet); y[3:6] = f, s, v; FN, c, Z = np.zeros(4), np.zeros(4), np.zeros
    for i in range(15000):
        y = step(P, y, 2e-4, Z(4), 0., Z(3), Z(3), 23., Z(5), Z(6), FN, c)
        if i % 50 == 0 and rotm(y[6:10])[2, 2] < .5: return True
    return False
if __name__ == '__main__':
    V = {'지금 (반폭 121.5)': {}, '반폭 90': dict(footy=90.), '반폭 150': dict(footy=150.), '반폭 180': dict(footy=180.), '반폭 220': dict(footy=220.), '앞뒤 +60': dict(footx=(91., 314.)), '반폭 150 + 앞뒤 +60': dict(footy=150., footx=(91., 314.))}; T = {}
    for n, k in V.items():
        T[n] = {}
        for mu in (.5,):
            P = build(aero=AE, mu=mu, **k)._replace(rho=1e-12, qd=np.zeros(3))
            for ax in ('옆', '앞', '뒤'):
                a = next((x for x in np.arange(.25, 4.01, .25) if tips(P, .5, x, ax, 5.)), None); T[n][f"{ax}, 마찰 0.5"] = a
        h = P.feet[0, 2]; I = P.I
        for ax, b, J0 in (('옆', min(P.feet[0, 1], -P.feet[1, 1]), I[0, 0]), ('앞', P.feet[0, 0], I[1, 1]), ('뒤', -P.feet[2, 0], I[1, 1])):      # 단단한 몸이 발 모서리에 걸려 도는 식 (각운동량 보존), 5도 기운 채
            q = np.hypot(h, b); J = J0+P.m*q*q; T[n][f'{ax}, 발이 완전히 걸림 (손 계산)'] = round(float(np.sqrt(2*P.m*G*q*(1-np.cos(np.arctan2(b, h)-np.radians(5)))/J)*J/(P.m*h)), 2)
        print(n, T[n], flush=True)
    a = load_aero(); (H/'results/tip.json').write_text(json.dumps(dict(meta=dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 공력='안 씀 (공기 없음)', 뜻='내려오는 속도 0.5 m/s, 가는 쪽으로 5도 기운 채 닿음, 추력 0. 60도 넘게 넘어지는 가장 느린 속도 m/s (0.25 칸, 4 까지 안 넘어지면 null). 발이 완전히 걸림 = 단단한 몸 손 계산 (마찰 100 모의는 수치가 흔들려 버림). 사후 추가 (PREREG 에 없던 것)'), 표=T), ensure_ascii=False, indent=1, default=float), encoding='utf8')
