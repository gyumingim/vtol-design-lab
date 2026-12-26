"""12-26 날개 클램프 볼트 받침이 닿는 몸통 벽 자리: 벽을 안쪽으로 두껍게 (닿는 면 y 45.4) + 자리 둘레 안쪽 모서리를 둥글림. 겉껍질 (지붕 3 mm 포함) 은 그대로 두고 속만 바꿈.
앞뒤 끝은 뚜껑 나사 구멍 Ø4 (247.2, 43 / 286.7, 43, 비스듬해 z 73 에서는 x 285) 과 1.8 mm 남게 둥글림을 1.7 로 줄임. 지붕 밑 모서리는 R1.5 (받침 지붕과 틈 2).
몸통에 쓰는 법: add, cut = seat(p, body);  body = (body - both(cut)) + both(add);  받침은 clamp_bolt_parts.part(dy=DY). 계산값, 실물 시험 전."""
import make_v3 as M, numpy as np, manifold3d as m3
Y0, R, RF, RT, X0, X1, Z0, Z1 = 45.4, 2.5, 1.7, 1.5, 252.7, 279.6, 57., 92.; DY = 49.4-Y0; REAR = __import__('os').environ.get('REAR', '빗면')      # 닿는 면 y, 둘레 둥글림 (앞뒤 끝 / 지붕 밑), 자리 상자
def seat(p, body, y_in=35.3):      # body = 고치기 전 몸통 (지붕이 있는 자리에만 모서리 살을 붙이려고). -> (더할 살, 팔 자리) 오른쪽. y_in = 안쪽으로 비우는 끝 (받침이 지나는 곳)
    hp = lambda L: m3.Manifold.hull_points(np.array(L, float)); rc = lambda y, e: [[x, y, z] for x in (X0-e*RF/R, X1+e*RF/R) for z in (Z0-e, Z1+e)]
    X, Z = M.CP['x'], M.CP['z']; full = M.loft(p, p['wall']-.3, 236, 300) ^ M.box(236, 300, 40, 70, 30, 92); a = [(R*(1-np.sqrt(max(0, 1-(u/R)**2))), u) for u in np.linspace(0, R, 8)]
    cut = M.add(*[hp(rc(Y0-d0, e0)+rc(Y0-d1-.001, e1)) for (d0, e0), (d1, e1) in zip(a, a[1:])])+hp(rc(Y0-R, R)+rc(y_in, R))
    room = M.loft(p, p['wall'], 236, 300); q = np.linspace(0, np.pi/2, 9); c0 = cut
    roof = (body ^ M.box(236, 300, 20, 70, 70, 100) ^ (M.loft(p, 0., 236, 300)-M.loft(p, p['wall']-.1, 236, 300))).translate([0, 0, -RT-.1])      # 진짜 지붕이 있는 자리 바로 밑 (뚜껑 턱이 파인 곳은 빠짐)
    def ero(d): return c0 ^ c0.translate([d, 0, 0]) ^ c0.translate([-d, 0, 0]) ^ c0.translate([0, -d, 0])
    cut = M.add(*[ero(RT*(1-np.sin(t))) ^ room.translate([0, 0, -RT*(1-np.cos(t))]) for t in q])+((c0 ^ room)-roof)      # 지붕 껍질을 남김 + 지붕 밑 모서리 (안쪽 면, 앞뒤 끝) 를 R1.5 로
    fil = M.box(X0-RF-.05, X1+RF+.05, 40.3, Y0+.1, 65, Z1)-room.translate([0, 0, -RT-.05]); fil = fil ^ roof      # 지붕 밑 모서리 살
    cut = cut+M.box(249.3, 251.8, 36, Y0, 77, 82.3)+M.box(249.3, 251.05, 36, 46.3, 77, 82.3)      # 앞쪽: 1.9 폭 틈을 사이에 두고 매달린 얇은 살을 남김없이
    flap = hp([[x, y, z] for x, z in ((280.6, 74.75), (280.6, 68), (287., 68), (287., 71.5)) for y in (36, Y0)])+M.box(280.95, 287., 36, 46.3, 68, 71.4); web = None
    if REAR == '빗면':      # 뒤쪽 깊은 덩이까지 45도 빗면 하나로 이음 (얇은 목이 두 단단한 덩이 사이 경첩이 되어 1.17 이던 자리)
        web = hp([[280.9, y, z] for y in (Y0+.02, 49.6) for z in (57., 74.8)]+[[x, y, z] for x in (287.3, 296.2) for y in (39.4, 49.6) for z in (68., 74.)]+[[296.2, 39.4, 60.], [296.2, 49.6, 57.]]) ^ full; web = web-M.scr_axis(M._outer(), M.cyl((0, 0, -9.), (0, 0, 0), M.D_INS), 286.7, 43.); cut = cut+flap
    elif REAR == '긴목':      # 덩이 앞을 깎아 목을 6 → 15 mm 로 (두께 y 46.3 그대로 이어 감), 나사 덩이 밑면 선은 그대로
        web = M.box(281.2, 296.2, 46.3, 49.6, Z0, 73.) ^ full; cut = cut+flap+hp([[x, y, z] for x, z in ((286.9, 71.5), (286.9, 55.), (296.2, 55.), (296.2, 67.2)) for y in (36, 46.3)])
    return ((M.box(X0-RF, X1+RF, Y0, 49.6, Z0, Z1)+M.box(X0-3, 283.2, 46.3, 49.6, Z0, Z1)+fil) ^ full)-cut+web-M.cyl((X, 30, Z), (X, 60, Z), M.CP['d']+M.PIN_FIT), cut      # 둘째 = 앞뒤 원래 덧살 (y 46.3) 과의 틈을 메움. 뚜껑 나사 덩이와의 좁은 틈 (y 44.4~46.3) 은 일부러 둠: 메우면 힘이 덩이로 몰려 1.43 (안 메우면 1.87)
def both(m): return m+m.mirror([0, 1, 0])
# ---- 12-26 초안 (판정 전): 날개 뿌리 판이 옆벽을 미는 힘을 받는 긴 받침 + 세로 띠 (안 '띠'), 거기에 옆벽 5 mm (안 '두꺼움')
LONG = 40.5; ROOF = 4.25; TX, TT, TR = (236., 296.), 2.0, 6.0      # 받침 판아래 (핀 중심에서 아래로 mm), 받침 지붕 낮춤, 두껍게 할 x, 더할 두께, 앞뒤 끝을 잇는 길이
def strip(p): return M.box(X0-RF, X1+RF, Y0, 53, 2, 58) ^ M.loft(p, p['wall']-.3, 236, 300)      # 자리와 같은 면 (y 45.4) 을 바닥까지
def thick(p):      # z 56 위는 뚜껑·뿌리 커넥터·맞춤 봉 자리라 아래쪽 벽만, 위아래 끝은 비스듬히 (2 를 5 mm 에 걸쳐)
    w0 = float(p['wall']); a, b = TX[0]-TR, TX[1]+TR; f = lambda x: w0+TT*float(np.clip(min((x-a)/TR, (b-x)/TR), 0, 1))
    t = (M.loft(p, w0-.3, a, b)-M.loft(p, f, a-.01, b+.01)) ^ m3.Manifold.hull_points([(x, y, z) for x in (a, b) for y, z in ((49.4-TT, 20.), (49.4-TT, 56.), (49.9, 61.), (60., 61.), (60., 15.), (49.9, 15.))]); return m3.Manifold.compose([z for z in t.decompose() if z.volume() > 5])
def wall(p, body, kind='띠'):      # 몸통 전체 (좌우) 를 고침. kind = '자리' (받침 자리만) / '띠' / '두꺼움'
    add, cut = seat(p, body); b = M.clean((body-both(cut))+both(add))
    if kind != '자리': b = M.clean(b+both(strip(p)))
    if kind == '두꺼움': b = M.clean(b+both(thick(p)))
    return b
def hardware():      # 오른쪽 금속 부품 (그림·겹침 점검용): 핀 끝은 핀끝y - DY
    import clamp_bolt_parts as CB; D = CB.D; c = CB.cyl; y1 = D['핀끝y']-D['어깨길이']; t = lambda m: m.translate([0, -DY, 0])
    return {'어깨볼트 Ø5x30 M4': t(c(y1, D['핀끝y'], 5)+c(y1-4, y1, 8)), '와셔 M5 머리 쪽': t(c(y1, y1+1, 10)-c(y1-1, y1+2, 5.3)), '금형스프링 12x6x25': t(c(y1+1, D['코앞면y']-1, 12)-c(y1, D['코앞면y'], 6)), '와셔 M5 받침 쪽': t(c(D['코앞면y']-1, D['코앞면y'], 10)-c(D['코앞면y']-2, D['코앞면y']+1, 5.3))}
def receiver(kind='띠'):      # 받침 (오른쪽, PETG). 왼쪽 = 거울 (y)
    import clamp_bolt_parts as CB; o = CB.D['판아래']; CB.D['판아래'] = o if kind == '자리' else LONG
    try: return CB.part(dy=DY, roof=ROOF)
    finally: CB.D['판아래'] = o
