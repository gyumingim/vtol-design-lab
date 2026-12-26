"""12-23 V 꼬리 (사용자: "꼬리 V형으로", "꼬리도 분리되게, 보관 편하게", "날개처럼 분리해서 가운데 부분은 꽂아서 보관").
가운데 = 꼬리관 Ø22 (몸통에 접착, 예전과 같음) + 가운데 블록 (11_, 관 끝에 접착). 좌우 V 판 (고정판 + 러더베이터) 은 블록에서 뗌:
  카본관 Ø10/8 (판에 접착, 블록 구멍에 꽂음) + 맞춤 봉 Ø4 (비틀림) + 혀 (블록) 에 M3x12 접시머리 1개 (판 밑면에서, 0.3 mm 당김 쐐기) + 서보 플러그 (꽂으면 연결).
좌표 = 페이지 mm (x 뒤로, 진짜 코끝 = x -63.75), y 오른쪽, z 위. 판 자리 좌표 (u, v, w) = (x, 판 두께 방향 + = 밑면 (V 바깥 아래), 판 길이 방향 = 꼭짓점에서).
python tools/vtail.py  -> 크기·용적 표 출력 (STL 은 make_v3.py 가 저장)."""
import sys, math, json, pathlib, numpy as np, manifold3d as m3
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M
ROOT = pathlib.Path(__file__).resolve().parent.parent
# ---- 크기 (AVL 비교로 고름, SPAN_2000_REPORT 13절. tools/vtail_aero.py)
VT = dict(G=42.0, c=140.0, bv=340.0, TE=990.0, ZT=46.5,      # 판 기울기 (수평에서) / 시위 (직사각) / 판 길이 (꼭짓점 = 꼬리관 축에서) / 뒷전 x / 꼭짓점 높이 = 꼬리관 축
          tc=0.10, hf=0.30, sJ=40.0, x1T=882.0, xB0=800.0, xB1=935.0,   # 두께 / 러더베이터 시위 비 / 블록 ↔ 판 이음 면 (꼭짓점에서) / 꼬리관 뒤 끝 / 블록 앞·뒤 끝
          rod=(10.0, 8.0, 10.4, 200.0, 6.0), rodX=(0.30, 13.0),          # 판 카본관 지름·속·구멍 / 판 속 길이 / 블록 구멍이 시작하는 w (꼭짓점 넘지 않음 → 밑으로 선 길) / x = 시위 30 %, 왼쪽은 13 mm 뒤 (꼭짓점 가까이에서 두 구멍이 안 만나게)
          pin=(4.0, 4.3, 12.0, 20.0, 14.0),                               # 맞춤 봉 Ø4: 구멍, 앞전에서 x, 판 속, 블록 속 길이
          tongue=(17.0, 31.0, 6.0, 20.0), scr=(24.0, 12.0, 0.3),          # 혀: 앞전에서 x0~x1, 두께, 길이 / 나사: 앞전에서 x, 이음 면에서 w, 쐐기 당김 (판 구멍이 바깥으로)
          srv=(23.5, 8.0, 16.8), srvP=(25.0, 0.46),                       # KST X08 (제조사 23.5 x 8 x 16.8) / 주머니: 이음 면에서 w, 앞쪽 x/c
          con=(7.8, 2.8, 15.0, 6.5), conX=0.486,                          # 서보 플러그 (JR 3핀) 하우징 폭·두께·길이 (가정, [확인 필요]), 판 쪽 (암) 이 이음 면 밖으로 나오는 길이 / x/c
          knuck=((6, 18), (78, 90), (180, 192), (284, 296)), split=None,  # 힌지 마디 (이음 면 밖 w) / 조각 나눔 w (None = 가운데)
          gap=0.4, hgap=1.5,
          cut=(233.0, 32.0, 292.0))      # 자를 길이: 판 카본관 Ø10/8, 맞춤 봉 Ø4, 힌지 봉 Ø3 (check_vtail 이 저장 도형의 구멍과 비교)
def P(k): return VT[k]
G = math.radians(VT['G']); CG_, SG_ = math.cos(G), math.sin(G)
XL = VT['TE']-VT['c']; XH = VT['TE']-VT['hf']*VT['c']      # 앞전, 힌지
def xR(side): return XL+VT['rodX'][0]*VT['c']+(VT['rodX'][1] if side < 0 else 0)
def yt(xc): return 5*VT['tc']*(0.2969*np.sqrt(xc)-0.126*xc-0.3516*xc**2+0.2843*xc**3-0.1036*xc**4)      # 닫힌 뒷전
def half(x): return float(yt(np.clip((x-XL)/VT['c'], 0, 1))*VT['c'])
SPLIT = VT['split'] or (VT['sJ']+VT['bv'])/2
def T(side):       # 판 자리 (u, v, w) -> 비행기. side +1 오른쪽, -1 왼쪽 (거울)
    s = side; return np.array([[1, 0, 0, 0], [0, s*SG_, s*CG_, 0], [0, -CG_, SG_, VT['ZT']]], float)
def at(side, u, v, w): return T(side)[:, :3]@np.array([u, v, w], float)+T(side)[:, 3]
def place(m, side): return m.transform(T(side)) if side > 0 else m.transform(T(1)).mirror([0, 1, 0])
def foil(n=120, x0=None, x1=None):
    b = (1-np.cos(np.linspace(0, math.pi, n)))/2; x = XL+b*VT['c']; y = yt(b)*VT['c']; pts = [(a, c) for a, c in zip(x, y)]+[(a, -c) for a, c in zip(x[::-1][1:-1], y[::-1][1:-1])]
    cs = m3.CrossSection([pts[::-1]])      # 반시계 (양의 넓이)
    if x0 is not None or x1 is not None: cs = cs ^ m3.CrossSection.square([(x1 or 2000)-(x0 or -1000), 100]).translate([x0 or -1000, -50])
    return cs
def ext(cs, w0, w1): return m3.Manifold.extrude(cs, w1-w0).translate([0, 0, w0])
def lbox(u0, u1, v0, v1, w0, w1): return M.box(u0, u1, v0, v1, w0, w1)
def lcyl_w(u, v, w0, w1, d): return M.cyl((u, v, w0), (u, v, w1), d)
def lcyl_v(u, w, v0, v1, d): return M.cyl((u, v0, w), (u, v1, w), d)
def lcyl_u(v, w, u0, u1, d): return M.cyl((u0, v, w), (u1, v, w), d)
RH = half(XH)        # 힌지 자리 반두께
RK = RH-1.3          # 힌지 마디 반지름 (힌지 봉 구멍 Ø3.2 둘레 살 1.3)
def knuck_w(): return [(VT['sJ']+a, VT['sJ']+b) for a, b in VT['knuck']]
# ---- 판 (판 자리 좌표, 오른쪽 기준. 왼쪽은 관 x 만 다르게 만들고 거울)
def panel_fixed(side=1):
    sJ, bv = VT['sJ'], VT['bv']; w0, w1 = sJ, bv; xf = XH-RH-VT['gap']; F = ext(foil(x1=xf), w0, w1)      # 고정판 뒤 끝 = 힌지 앞 (러더베이터 둥근 앞전 반지름 + 틈)
    kn = M.add(*[(lcyl_w(XH, 0, a, b, 2*RK)+lbox(xf-1, XH, -RK, RK, a, b)) ^ ext(foil(), a, b) for a, b in knuck_w()])      # 힌지 마디: 힌지 축 둘레 원통 + 고정판까지 다리
    F = F+kn
    D, _, Dh, Lin, _ = VT['rod']; xr = xR(side); pd, ph, px, pin_in, _ = VT['pin']; t0, t1, tt, tl = VT['tongue']; sx, sw, sd = VT['scr']
    cut = [lcyl_w(xr, 0, w0-1, w0+Lin+.5, Dh),                                  # 카본관 구멍 (접착)
           lcyl_w(XL+px, 0, w0-1, w0+pin_in+.5, ph),                            # 맞춤 봉 구멍 (접착)
           lbox(XL+t0-.2, XL+t1+.2, -tt/2-.2, tt/2+.2, w0-1, w0+tl+.5),         # 혀 홈
           lcyl_w(XH, 0, w0-1, w1+1, 3.2)]                                       # 힌지 봉 Ø3 (마디에 접착)
    us, ws = XL+sx, w0+sw+sd; vs = half(us)                                      # 나사: 판 밑면 (v +) 에서 위로. 판 구멍은 쐐기만큼 바깥 (w +)
    cut += [lcyl_v(us, ws, -vs+.9, vs+1, 3.9), cone_v(us, ws, vs)]
    # 서보 주머니 (밑면에서 깊이 8.6, 귀 자리 포함 길이 33)
    L_, T_, W_ = VT['srv']; pw0 = w0+VT['srvP'][0]; pu0 = XL+VT['srvP'][1]*VT['c']-.3; vb = half(pu0+W_+.6)
    cut += [lbox(pu0, pu0+W_+.6, vb-8.6, 20, pw0-4.75, pw0+L_+.6+4.75)]
    # 플러그 (암, 판에 붙음): 이음 면에서 안쪽으로 8.5 깊이 (0.3 놂), 선 길 → 서보 주머니
    cw, ct, cl, co = VT['con']; cu = XL+VT['conX']*VT['c']
    cut += [lbox(cu-cw/2-.3, cu+cw/2+.3, -ct/2-.3, ct/2+.3, w0-1, w0+cl-co), lcyl_w(cu, 0, w0+cl-co-1, pw0, 4.5)]
    return F-M.add(*cut)
def cone_v(u, w, vs):       # 접시머리 M3 (머리 Ø6, 90도) 자리: 밑면 (v = vs) 에서 Ø6.4 → 안으로
    h = 3.2; c = m3.Manifold.cylinder(h, 0.0, 3.2, 67).rotate([0, 0, 2.7])     # z 0 (점) → z h (Ø6.4). 67 각 = 구멍 다각형과 꼭짓점이 겹치지 않게 (겹치면 닫힘 깨짐)
    c = c.transform(np.array([[1, 0, 0, u], [0, 0, 1, vs+.6-h], [0, -1, 0, w]], float))     # z -> v, 넓은 쪽이 밑면 밖 0.6
    return c
def rudder(side=1):
    sJ, bv = VT['sJ'], VT['bv']; w0, w1 = sJ+VT['hgap'], bv
    R = ext(foil(x0=XH), w0, w1)+(lcyl_w(XH, 0, w0, w1, 2*RH-.1) ^ ext(foil(), w0, w1))      # 앞 원통 반지름 RH-0.05: 날개꼴 겉면과 접하면 닫힘이 깨짐
    cut = [lcyl_w(XH, 0, w0-1, w1+1, 3.3)]+[lcyl_w(XH, 0, a-.5, b+.5, 2*RK+1.0)+lbox(0, XH+RK+.5, -50, 50, a-.5, b+.5) for a, b in knuck_w()]      # 마디 자리는 힌지 뒤 RK+0.5 까지 비움
    return R-M.add(*cut)
def rods_local(side=1):     # (이름, 축 점 2개, 지름) 판 자리. 꽂힌 자리 그대로
    D, d, Dh, Lin, w0r = VT['rod']; sJ = VT['sJ']; pd, ph, px, pin_in, pin_out = VT['pin']; xr = xR(side)
    L = VT['cut']; r0, p0, h0 = w0r+1, sJ-pin_out+1, sJ+VT['knuck'][0][0]+.5      # 자를 길이 (1 mm 단위) 그대로, 구멍 시작에서 1 / 0.5 mm 띄움
    return {'V 판 카본관 Ø10/8': ((xr, 0, r0), (xr, 0, r0+L[0]), D), 'V 판 맞춤 봉 Ø4': ((XL+px, 0, p0), (XL+px, 0, p0+L[1]), pd),
            '러더베이터 힌지 봉 Ø3': ((XH, 0, h0), (XH, 0, h0+L[2]), 3.0)}
RODWALL = dict(w=(26.9, 39.7), r=9.9, fill=((9.5, 27., 40.), (9.5, 2., 15.)))      # 12-26 블록 관 구멍 (Ø10.4) 옆 얇은 살 1.7 mm 에 3 mm 더함 (w = 판 길이 방향, 바깥 반지름), 구멍 바깥쪽·안쪽 끝 둘레는 꽉 채움 (반지름, w0, w1). 1 mm 칸 전단 포함 최저 2.18 / 2.94 (문턱 1.7, 예전 안쪽 끝 1.59). 계산값
def rodfill(): return M.add(*[place(lcyl_w(xR(s), 0, a, b, 2*r), s) for s in (1, -1) for r, a, b in RODWALL['fill']])
def block():
    sJ = VT['sJ']; R0 = 11.0+2.5; R1 = 20.0; zt = VT['ZT']; x0, x1 = VT['xB0'], VT['xB1']
    disc = lambda x, r: M.cyl((x, 0, zt), (x+.01, 0, zt), 2*r)
    pod = M.hull(disc(x0, R0), disc(848, R1), disc(906, R1), disc(x1-.01, 9.0))
    stub = ext(foil(x1=x1), 0, sJ)
    B = M.add(pod, place(stub, 1), place(stub, -1))
    t0, t1, tt, tl = VT['tongue']; tg = lbox(XL+t0, XL+t1, -tt/2, tt/2, sJ-2, sJ+tl) ^ ext(foil(), sJ-2, sJ+tl)
    B = M.add(B, place(tg, 1), place(tg, -1))
    B = M.add(B, *[place(lcyl_w(xR(s), 0, *RODWALL['w'], 2*RODWALL['r']), s) for s in (1, -1)])
    cut = [M.cyl((x0-1, 0, zt), (VT['x1T'], 0, zt), 22.4)]
    D, _, Dh, Lin, beyond = VT['rod']; pd, ph, px, _, pin_out = VT['pin']; sx, sw, _ = VT['scr']; cw, ct, cl, co = VT['con']; cu = XL+VT['conX']*VT['c']
    for s in (1, -1):
        cut += [place(lcyl_w(xR(s), 0, beyond, sJ+1, Dh), s), place(lcyl_w(XL+px, 0, sJ-pin_out, sJ+1, ph), s),
                place(lcyl_v(XL+sx, sJ+sw, -tt/2-1, tt/2+1, 4.0), s),                                                     # 인서트 M3x5.7 (혀 두께 6, 밑면에서 넣음)
                place(lbox(cu-cw/2-.2, cu+cw/2+.2, -ct/2-.2, ct/2+.2, sJ-co-cl-.5, sJ+1), s)]                              # 플러그 (수, 블록에 붙음) + 암이 들어오는 자리
        cut += [M.hull(*[m3.Manifold.sphere(4.25, 32).translate(list(q)) for q in seg]) for seg in zip(wire_path(s)[:-1], wire_path(s)[1:])]
    return B-M.add(*cut)
def wire_path(s, full=False):      # 꼬리관 속 (축) → 관 끝에서 6 mm 내려 (판 관 구멍 밑) → 뒤로 → 플러그 자리 바닥. 블록 선 길 Ø8.5 (서보 플러그 7.8 x 2.8 이 지나감, 계산)
    zt = VT['ZT']; cu = XL+VT['conX']*VT['c']; wb = VT['sJ']-VT['con'][3]-VT['con'][2]-.5
    end = at(s, cu, 0, wb+1.0); low = (cu, 0, zt-6.0)
    return [(VT['x1T']-12, 0, zt), (VT['x1T']+4, 0, zt-5.0), low, tuple(end)]
def hinge_ok():      # 러더베이터를 ±25도 돌릴 때 고정판과 겹침
    F, R = panel_fixed(1), rudder(1); out = {}
    for a in (-25, -15, 0, 15, 25):
        r = R.translate([-XH, 0, 0]).rotate([0, 0, a]).translate([XH, 0, 0]); out[a] = round((r ^ F).volume(), 3)
    return out
def parts():
    """비행기 자리 부품: dict(이름: 매니폴드)."""
    out = {'V 꼬리 가운데 블록': block()}
    for s, n in ((1, '오른쪽'), (-1, '왼쪽')):
        F = panel_fixed(s); Rv = rudder(s)
        out[f'V 판 {n} 고정 뿌리'] = place(F ^ M.box(0, 2000, -100, 100, -10, SPLIT), s); out[f'V 판 {n} 고정 끝'] = place(F ^ M.box(0, 2000, -100, 100, SPLIT, 1000), s)
        out[f'러더베이터 {n} 뿌리'] = place(Rv ^ M.box(0, 2000, -100, 100, -10, SPLIT), s); out[f'러더베이터 {n} 끝'] = place(Rv ^ M.box(0, 2000, -100, 100, SPLIT, 1000), s)
    return out
def hard(side):        # 판에 붙는 관·봉 (비행기 자리)
    return {k: place(M.cyl(a, b, d), side) for k, (a, b, d) in rods_local(side).items()}
# ---- 크기 셈 (투영 넓이 / NACA 823 cos² · sin²)
def sizes(cg=202.725, S=.408, cw=.204, b=2.0):
    St = 2*VT['c']*VT['bv']/1e6; l = (VT['TE']-.75*VT['c']-cg)/1e3
    return dict(S_V_m2=St, 팔_m=l, Vh_투영=St*CG_*l/(S*cw), Vv_투영=St*SG_*l/(S*b), Vh_cos2=St*CG_**2*l/(S*cw), Vv_sin2=St*SG_**2*l/(S*b),
                끝_y=VT['bv']*CG_, 끝_z=VT['ZT']+VT['bv']*SG_, 노출길이=VT['bv']-VT['sJ'], 러더베이터시위=VT['hf']*VT['c'])
if __name__ == '__main__':
    print(json.dumps(sizes(), ensure_ascii=False, indent=1)); print('힌지 겹침', hinge_ok())
    for k, m in parts().items(): print(k, np.round(np.ptp(np.array(m.bounding_box()).reshape(2, 3), 0), 1), round(m.volume()/1000, 1), 'cm3')
