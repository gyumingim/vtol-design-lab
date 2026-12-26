"""12-24 앞 모터 받침 (T-Motor AT3520 Long Shaft 실물 도면·STEP 에 맞춤). python tools/nose_mount.py [결과 json] = 강도 손 계산
모터 (제조사 2D 도면 + STEP 에서 직접 잼): 몸통 Ø43 x 43 mm, 붙는 면 = 긴 축 쪽, M3 4개 Ø25 원 (십자, 판 두께 4 mm 를 뚫고 지나감 = 나사가 4 mm 넘게 들어가면 안 됨),
  긴 축 Ø5 가 붙는 면 뒤로 20 mm (돌아감), 축 고리 Ø11 x 5.5, 앞 어댑터 Ø22 x 6 + M6 (M3 4개 Ø15 원).
구조: 받침 플러그 (19, 몸통 1 뒤에서 밀어 넣어 M3 4개) + 모터 어댑터 (32, 모터에 M3x8 4개로 먼저 붙임) → 코 앞에서 밀어 넣고 모터 옆으로 긴 2.5 mm 육각렌치를 넣어 M3x12 4개.
  몸통을 다 붙인 뒤에도 앞에서 모터를 떼고 끼움. 축 끝은 플러그 속 막힌 구멍 안 (배터리 쪽 3 mm 벽). + 코 연장 고리 (33, PLA, 입술에 접착): 모터가 입술 앞으로 18 mm 나온 것을 덮음.
좌표: 비행기 자리 (페이지 x, 코 입술 = plugDX = -63.75). 몸통 조각 1 은 안 바뀜 (플러그 겉모양·옆 나사 4개 그대로)."""
import sys, json, math, pathlib, datetime
import manifold3d as m3, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
MOT = dict(D=43.0, L=43.0, pcd=25.0, plate=4.0, shaft=5.0, sL=20.0, colD=11.0, colL=5.5, stub=2.0, flD=22.0, flT=6.0, base=(19.0, 21.5, 9.0), g=218)   # base = 붙는 면 반지름, 9 mm 앞에서 반지름
PF, PB = -28.75, -13.75                       # 플러그 앞·뒤 면
AD = dict(t=10.0, R=26.5, bore=14.0, d=3.3, cb=6.2, seatM=4.5, rS=23.5, seatS=6.3, lenM=8.0, lenS=12.0)   # 어댑터: 두께, 반지름 (입술 속 26.97), 나사 자리 두께 (모터 / 플러그), 나사 원
F = PF-AD['t']                                # 모터 붙는 면 x (-38.75)
BORE = 12.0                                   # 플러그 축 구멍 깊이 (뒤 3 mm 막음)
FLG = F-MOT['L']-MOT['flT']                   # 어댑터 (금속) 앞 면 = 스피너 뒤판이 닿는 면
PLATE, HUB = 2.0, 10.0                        # 스피너 뒤판 두께, APC 10x7E 허브 두께 (가정 [확인 필요])
XPROP = FLG-PLATE-HUB/2                       # 프롭 가운데 면
RING = dict(x0=FLG+4.0, ri=27.2, ro=30.0)     # 코 연장 고리: 앞 끝 = 스피너 뒤판에서 4 mm 뒤 (바람 들어가는 틈)
MASS = {'출력 모터 어댑터 AT3520 (PETG 100 %)': (17.7, (F+PF)/2, '3mf 순무게'), '출력 코 연장 고리 (PLA)': (11.3, (RING['x0']-63.75)/2, '3mf 순무게'), '모터 나사 M3x8 ×4 + M3x12 ×4 + 인서트 ×4': (9.5, (F+PF)/2, '추정')}   # 새 부품 g, 페이지 x
PLUG_G, XMOT, XSPIN = 38.3, F-MOT['L']/2, XPROP-9      # 플러그 순무게 (3mf), 모터 가운데 (통 가운데, 추정), 스피너 + 어댑터 무게 자리 (추정)
DG = [45, 135, 225, 315]; AX = [0, 90, 180, 270]
def rot(m, a, H): return m.translate([0, 0, -H]).rotate([a, 0, 0]).translate([0, 0, H])
def rod(r, a, x0, x1, d, H): c, s = math.cos(math.radians(a)), math.sin(math.radians(a)); return M.cyl((x0, r*c, H+r*s), (x1, r*c, H+r*s), d)
def win(x0, x1, r0, r1, w, a, H, c=1.5):      # 바람·전선 창 (모서리 45도 깎음)
    q = m3.Manifold.batch_hull([M.box(x0, x1, r0+c, r1-c, H-w/2, H+w/2), M.box(x0, x1, r0, r1, H-w/2+c, H+w/2-c)]); return rot(q, a, H)
def plug(old, H, dx):
    """옛 플러그 (0 자리) → 구멍을 메우고 새로 팜. 겉모양·옆 인서트 4개는 그대로."""
    p = old.translate([dx, 0, 0])+M.cyl((PF, 0, H), (PB, 0, H), 28)
    p -= M.add(M.cyl((PF-1, 0, H), (PF+BORE, 0, H), AD['bore']), *[rod(AD['rS'], a, PF-1, PF+9, M.D_INS, H) for a in DG],
               *[win(PF-1, PB+1, 10.3, 18.8, 10, a, H) for a in DG], *[win(PF-1, PB+1, 15.0, 26.0, 16, a, H) for a in (0, 180)])
    return p.translate([-dx, 0, 0])
def adapter(H):
    a = M.cyl((F, 0, H), (PF, 0, H), 2*AD['R'])
    return a-M.add(M.cyl((F-1, 0, H), (PF+1, 0, H), AD['bore']), *[rod(MOT['pcd']/2, q, F-1, PF+1, AD['d'], H)+rod(MOT['pcd']/2, q, F+AD['seatM'], PF+1, AD['cb'], H) for q in AX],
                   *[rod(AD['rS'], q, F-1, PF+1, AD['d'], H)+rod(AD['rS'], q, F-1, PF-AD['seatS'], AD['cb'], H) for q in DG],
                   *[win(F-1, PF+1, 10.5, 18.5, 8.5, q, H) for q in DG], *[win(F-1, PF+1, 17.5, 40, 14, q, H) for q in (0, 180)])      # 12-26: 위아래 바깥 창은 메움 (플러그에 이어지는 창이 없던 자리), 플러그 나사 머리 밑 5.5 → 6.3 (M3x12 물림 5.7 = 인서트 길이)
def ring(H, lip): x0, r = RING['x0'], RING['ro']; return M.cyl((x0, 0, H), (lip, 0, H), 2*r)-M.cyl((x0-1, 0, H), (lip+1, 0, H), 2*RING['ri'])
def motor(H, x=0.0):
    """모터 겉모양 {이름: 도형}: 안 도는 바닥, 도는 통, 축, 축 고리, 앞 어댑터."""
    b0, b1, bl = MOT['base']; c = lambda a, b, d: M.cyl((a+x, 0, H), (b+x, 0, H), d); T = M.trimesh.creation
    cone = m3.Manifold.batch_hull([c(F-.01, F, 2*b0), c(F-bl-.01, F-bl, 2*b1)])
    return {'바닥': cone, '통': c(F-MOT['L'], F-bl, MOT['D']), '축': c(F-MOT['L']-MOT['stub'], F+MOT['sL'], MOT['shaft']), '축 고리': c(F, F+1.75+MOT['colL']+3, MOT['colD']), '앞 어댑터': c(FLG, F-MOT['L'], MOT['flD'])+c(FLG-24, FLG, 6)}
def screws(H):
    """나사 (머리 포함): 모터 M3x8 4개 (어댑터 뒤에서), 어댑터 M3x12 4개 (앞에서)."""
    m = [rod(MOT['pcd']/2, q, F+AD['seatM']-AD['lenM'], F+AD['seatM'], 3, H)+rod(MOT['pcd']/2, q, F+AD['seatM'], F+AD['seatM']+3, 5.5, H) for q in AX]
    x = PF-AD['seatS']; s = [rod(AD['rS'], q, x, x+AD['lenS'], 3, H)+rod(AD['rS'], q, x-3, x, 5.5, H) for q in DG]; return m, s
def key(H): return [rod(AD['rS'], q, RING['x0']-60, PF-AD['seatS']-1, 2.9, H) for q in DG]      # 긴 2.5 mm 육각렌치 (모서리 사이 2.9)
def strength():
    g = 9.80665; m = (MOT['g']+45)/1e3; n = 15.6; xm = F-MOT['L']/2; arm = (PF-xm)/1e3; Fz = m*g*n; Mm = Fz*arm; T, Q = 45., .8
    r1, r2, r3 = MOT['pcd']/2e3, AD['rS']/1e3, .034; out = {}
    b = AD['cb']/2; A1 = math.pi/4*(5.5**2-AD['d']**2)                                    # 머리 밑 닿는 넓이
    mot = Mm/(2*r1)+T/4; ad = Mm/(4*r2*math.sin(math.pi/4))+T/4                           # 나사 하나 당김 (십자 / 45도)
    out['모터 나사 M3x8 당김 N'] = round(mot, 1); out['머리 밑 PETG 눌림 MPa'] = round(mot/A1, 2); out['알루미늄 나사산 전단 안전율'] = round(120*math.pi*2.5*3.5*.5/mot, 1)
    out['어댑터 나사 M3x12 당김 N'] = round(ad, 1); out['인서트 뽑힘 안전율 (PETG 400 N 가정)'] = round(400/ad, 1)
    w = AD['seatS']; L = AD['rS']-MOT['pcd']/2; sg = 6*ad*L/(12*w*w); out['어댑터 휨 MPa (폭 12, 두께 5.5)'] = round(sg, 2); out['어댑터 휨 안전율 (층 방향 30 MPa, 집중 2배)'] = round(30/(2*sg), 1)
    rad = math.hypot(Fz/4, T/4+(Fz*((PF+PB)/2/1e3-xm/1e3))/(2*r3)+Q/(4*r3)); out['옆 나사 M3 하나 전단 N'] = round(rad, 1); out['몸통 벽 PLA 눌림 MPa (3 mm)'] = round(rad/9, 2); out['몸통 벽 안전율 (30 MPa, 집중 2배)'] = round(30/(2*rad/9), 1)
    out['최소안전율'] = min(v for k, v in out.items() if '안전율' in k)
    return dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 하중=dict(무게g=round(m*1e3), g=n, 추력N=T, 돌림힘Nm=Q, 팔mm=round(arm*1e3, 1), 굽힘Nm=round(Mm, 2)), 가정='손 계산. 하드 랜딩 15.6 g 와 전 스로틀 (45 N, 0.8 N m, 추정) 이 같이 온다고 봄. PETG 채움 100 % 근처 (벽 5줄)', 결과=out,
                자리=dict(모터면=F, 축끝=F+MOT['sL'], 플러그뒤=PB, 막힌벽=PB-PF-BORE, 프롭면=XPROP, 고리앞=RING['x0'], 모터나사물림=AD['lenM']-AD['seatM']))
if __name__ == '__main__':
    r = strength(); print(json.dumps(r, ensure_ascii=False, indent=1))
    if len(sys.argv) > 1: pathlib.Path(sys.argv[1]).write_text(json.dumps(r, ensure_ascii=False, indent=1), encoding='utf8')
