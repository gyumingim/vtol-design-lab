"""페이지 (fuselage.html) 의 타공판·다리 자리를 읽는 도구 (page, kabsch). 다리·짐판 모양은 tools/legs2.py (12-24).
페이지의 출력 자세 (slimSTL) 와 비행기 자리 도형은 점 순서가 같음 → 두 점 무리를 맞춰 돌림·옮김을 정확히 구하고, 저장된 출력 STL 의 점이 페이지 출력 자세와 같은지도 봄.
좌표 = make_v3 와 같음 (mm, x 뒤로, y = 페이지 z, z 위). python tools/legs_place.py [결과 json] = 맞는지 검사 (겹침·땅·프롭)."""
import sys, json, math, pathlib, datetime, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params as VP, make_v3 as M
JS = r'''
window.__legs=()=>{ const k=10*SC, a=g=>{ const q=g.getAttribute('position').array, o=[]; for(let i=0;i<q.length;i+=3) o.push([q[i]*k,q[i+2]*k,q[i+1]*k]); return o; }, p=effW(hwP(P)), L=lastLeg.legs.filter(l=>l.geo), F=L.find(l=>l.sx<0), R=L.find(l=>l.sx>0), S=slimSTL(lastLeg), z=Math.min(...lastMount.pts.map(([x])=>section(Math.min(p.L,x),p).zb))-0.01;
 return {front:[a(F.geo),a(S[0][0])], rear:[a(R.geo),a(S[1][0])], rails:[a(mergeGeos([F.rail,R.rail])),a(S[2][0])], plate:[a(lastPlate.geo).map(q=>[q[0]+p.mx*k,q[1],q[2]+z*k]),a(lastPlate.geo)], solid:[F,R].map(l=>({v:a(l.outer),f:[...l.outer.getIndex().array],c:Object.fromEntries(Object.entries(l.cut).map(([n,v])=>[n,JSON.parse(JSON.stringify(v),(q,w)=>typeof w==='number'?w*k:w)]))})), zg:lastLeg.zg*k, slide:RAIL.slide*k, pushD:p.pushD*k, mount:lastMount.pts.map(([x,y])=>[x*k,y*k]), holes:lastLeg.legs.flatMap(l=>l.holes).map(([x,y])=>[x*k,y*k])}; };
'''
def page():
    js0 = VP.JS; ev = 'window.__v3=()=>'      # v3_params 의 창 없는 브라우저를 그대로 씀 (돌려주는 값만 다리로)
    try: VP.JS = js0.replace(ev, 'window.__v3=()=>window.__legs();window.__v3old=()=>', 1)+JS; return VP.read()
    finally: VP.JS = js0
def kabsch(a, b):      # b -> a (돌림 + 옮김, 거울 안 됨)
    a, b = np.array(a, float), np.array(b, float); ca, cb = a.mean(0), b.mean(0); u, _, vt = np.linalg.svd((b-cb).T@(a-ca)); d = np.sign(np.linalg.det(vt.T@u.T)); R = vt.T@np.diag([1, 1, d])@u.T
    T = np.eye(4); T[:3, :3] = R; T[:3, 3] = ca-R@cb; return T, float(np.abs(b@R.T+T[:3, 3]-a).max())
def placed(info=None, dst=None):
    """[(이름, 메시)] 타공판·다리 앞·뒤·짐판, 저장된 STL 그대로 (tools/legs2.py). 12-24 레일·걸쇠 다리는 없앰 (옛 코드 = 커밋 ec794c2)."""
    import legs2 as L; info is not None and info.update(zg=L.ZG); return L.placed(dst)
