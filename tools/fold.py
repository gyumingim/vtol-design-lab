"""12-19 붐 접이 관절 (보관용) 자리·도는 길. 관절은 사는 부품이라 STL 은 없음.
부품: NEM DIY-TFM2530MM (Ø25 관이 안에 들어가는 알루미늄 접이 관절, 돌려 잠그는 고리).
  https://uavrc.com/Fold_Mechanism_Carbon_Tubes_Extension_Connectors_Frame_Chassis-Drones_Multicopters/Folding-Tube-Mechanism-Extension-Folding-System-Carbon-Round-Boom-25mm-30mm
  판매처 그림 값: 길이 99.5 (44 + 17.5 + 38), 안지름 25, 바깥 28, 고리 Ø40 x 34.65, 약 90도 접힘, 약 82 g.
  가정 (값이 공개 안 됨): 핀은 가운데 옆 16 mm, 선 창은 핀 반대쪽 약 19 x 8.7 (같은 꼴 RJX 26 mm 도면에서 잼). 견디는 하중은 공개 안 됨 -> 시험 필요."""
import sys, pathlib, numpy as np, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
J = dict(L=99.5, deep=(44.0, 38.0), mid=17.5, od=28.0, ring=(40.0, 34.65), pin=16.0, g=82.0, win=(19.0, 8.7))
XH = (10.0, 408.0)          # 접는 자리 x (앞 = 앞전 앞 137 mm, 뒤 = 뒷전 뒤 57 mm). 앞은 접은 모터가 피토관 앞을 지나고 무게중심이 앞으로 오게 이만큼 앞에 둠
MOT, MOT_H, PROP, BLADE = 55.6, 33.9, 457.2, 45.0      # 모터 Ø, 높이, 프롭, 날 폭 (가정)
F100 = 4.644*9.81           # 리프트 모터 하나 100 % (N), 80 % = x0.705
def sgn(k): return -1 if k == 0 else 1         # 모터가 있는 쪽 (앞 = -x)
def tubes(p, k):           # (짧은 관, 바깥 관) 의 x 범위
    xa, xb = M.hub_x()[:2]; s, x = sgn(k), XH[k]; return ((x+J['mid']/2, xa), (p['boomX0'], x-J['mid']/2)) if k == 0 else ((xb, x-J['mid']/2), (x+J['mid']/2, p['boomX1']))
def cx(p, a, b, d): return M.cyl((a, p['boomY'], p['boomZ']), (b, p['boomY'], p['boomZ']), d)
def still(p, k):           # 안 움직이는 쪽 관절 반쪽
    s, x = sgn(k), XH[k]; return cx(p, *sorted((x, x-s*(J['mid']/2+J['deep'][0]))), J['od'])
def half(p, k):            # 움직이는 쪽 관절 반쪽 + 고리 (고리는 모터 쪽으로 밀어 둠 -> 열린 모습)
    s, x = sgn(k), XH[k]; return cx(p, *sorted((x, x+s*(J['mid']/2+J['deep'][1]))), J['od'])
def ring(p, k, slid=0.0): s, x = sgn(k), XH[k]+sgn(k)*slid; return cx(p, x-J['ring'][1]/2, x+J['ring'][1]/2, J['ring'][0])
STRAP = dict(w=20.0, t=3.0, g=3.0)      # 12-25 2차 멈춤: 벨크로 끈 (폭 20, 길이 200) 을 잠근 고리 바로 뒤 (모터 쪽) 관절 통에 두 바퀴. 고리가 풀려도 모터 쪽으로 못 밀려 접히지 않음. 두께·무게 추정
def strap(p, k): s, x = sgn(k), XH[k]+sgn(k)*(J['ring'][1]/2+.5); return cx(p, *sorted((x, x+s*STRAP['w'])), J['od']+2*STRAP['t'])-cx(p, *sorted((x-1, x+s*STRAP['w']+1)), J['od'])      # 편 채 (관절 통 바깥 반쪽 위)
def motor(p, k): x, Z = p['liftX'][k], p['boomZ']; return M.cyl((x, p['boomY'], Z+12.5), (x, p['boomY'], Z+12.5+MOT_H), MOT)+M.box(x-30, x+30, p['boomY']-30, p['boomY']+30, Z-18, Z+18)      # 모터 + 클램프 둘레 (60 x 60 x 36 상자, 넉넉히)
def blade(p, k): x, Y, Z = p['liftX'][k], p['boomY'], p['boomZ']+14+MOT_H; return M.box(x-PROP/2, x+PROP/2, Y-BLADE/2, Y+BLADE/2, Z, Z+12)      # 프롭을 붐과 나란히 돌려 둔 것
def pivot(p, k): return (XH[k], p['boomY']+J['pin'])
def turn(p, k, m, deg):    # 오른쪽 기준, 바깥 (+y) 으로 접음
    x, y = pivot(p, k); return m.translate([-x, -y, 0]).rotate([0, 0, sgn(k)*deg]).translate([x, y, 0])
def arm(p, k): return abs(p['liftX'][k]-XH[k])
def loads(p): return [dict(arm=round(arm(p, k), 1), M100=round(F100*arm(p, k)/1000, 2), M80=round(.705*F100*arm(p, k)/1000, 2), press=round(6*F100*arm(p, k)/J['deep'][1]**2/25, 2)) for k in (0, 1)]
if __name__ == '__main__':
    import v3_params; p = v3_params.read(); print('관 자르는 길이', [[round(b-a, 1) for a, b in tubes(p, k)] for k in (0, 1)]); print(loads(p))
