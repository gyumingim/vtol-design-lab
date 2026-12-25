"""12-23 V 꼬리 중립점·방향 안정 (aero_np 의 AVL + VLM + 몸통·프롭 항 그대로, 꼬리만 V 판 2장으로). python tools/vtail_aero.py [결과 json] [후보 json]
후보 = [[각도, 시위, 판 길이], ...] (없으면 고른 값 하나). 판은 꼬리관 축 (y 0, z 46.5) 에서 시작, 뒷전 x = vtail.VT['TE']. 예전 ㅗ 꼬리 값 (np_chosen.json) 과 같은 조건."""
import sys, json, pathlib, numpy as np, aerosandbox as asb
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import aero_np as AN, vtail as VT
import os; AVL = os.environ.get('AVL_EXE') or str(pathlib.Path.home()/'Desktop/비행기/design/analysis/tools/avl352.exe')      # 다른 곳에 있으면 환경 변수 AVL_EXE
d = json.loads((VT.ROOT/'results_2m/page_2m.json').read_text(encoding='utf8'))[0]; orig = AN.plane
def vplane(G, c, bv, xTE=VT.VT['TE'], zc=VT.VT['ZT']):
    def pl(d, tail=True):
        ap = orig(d, False)
        if tail:
            n = asb.Airfoil('naca0010'); g = np.radians(G)
            ap.wings.append(asb.Wing(name='VT', symmetric=True, xsecs=[asb.WingXSec(xyz_le=[(xTE-c)/1e3, s*np.cos(g)/1e3, (zc+s*np.sin(g))/1e3], chord=c/1e3, airfoil=n) for s in (0., bv)]))
        return ap
    return pl
def proj(G, c, bv, cg=(d['cg1']+d['cg2'])/2, S=.408, cw=.204, b=2.0, xTE=VT.VT['TE']):
    St = 2*c*bv/1e6; g = np.radians(G); l = (xTE-.75*c-cg)/1e3
    return dict(S=St, Vh=St*np.cos(g)*l/(S*cw), Vv=St*np.sin(g)*l/(S*b), Vh_cos2=St*np.cos(g)**2*l/(S*cw), Vv_sin2=St*np.sin(g)**2*l/(S*b), l=l)
if __name__ == '__main__':
    C = json.loads(sys.argv[2]) if len(sys.argv) > 2 else [[VT.VT['G'], VT.VT['c'], VT.VT['bv']]]; R = dict(만든때='2026-12-23', 기준='예전 ㅗ 꼬리 (같은 프로그램, 같은 날개·몸통)', 후보=[])
    b = AN.run(d, AVL); R['예전'] = dict(np_avl=b['np_avl'], np_vlm=b['np'], Cnb_avl=b['avl_Cnb'], Cnb_vlm=b['Cnb'], Clb_avl=b['avl_Clb'], Vh=d['Vh'], Vv=d['Vv']); print('예전', R['예전'], flush=True)
    for G, c, bv in C:
        AN.plane = vplane(G, c, bv); r = AN.run(d, AVL); AN.plane = orig
        q = dict(G=G, c=c, bv=bv, **proj(G, c, bv), np_avl=r['np_avl'], np_vlm=r['np'], Cnb_avl=r['avl_Cnb'], Cnb_vlm=r['Cnb'], Clb_avl=r['avl_Clb'], Clb_vlm=r['Clb']); q['np_나쁜쪽'] = min(q['np_avl'], q['np_vlm'], R['예전']['np_avl'] if False else 1e9); R['후보'].append(q); print(json.dumps(q), flush=True)
    if len(sys.argv) > 1 and sys.argv[1] != '-': json.dump(R, open(sys.argv[1], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
