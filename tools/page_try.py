"""fuselage.html 의 입력을 잠깐 바꿔 본 값 (파일은 안 고침). python tools/page_try.py '[{"b":266.667,"hsB":60}, ...]' [결과 json]
페이지 값은 설계 cm. 실제 mm = cm x 10 x SC (0.75). 꼬리 용적·간격·조각 크기·경고 글을 돌려줌."""
import sys, json, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params as V
from playwright.sync_api import sync_playwright
JS = r'''
window.__try=(o)=>{ for(const k in o) P[k]=o[k]; render(); const p=effW(hwP(P)), ti=lastTail.info, X=ti.X, Q=X.Q, wp=wingPlan(p), AZ=ailZone(p), af=airfoil(p,80), k=10*SC;
 const LO=sparLoads(p,2.5);
 return { in:{b:p.b,hsB:p.hsB,hsC:p.hsC,vfH:p.vfH,vfC:p.vfC,tbX1:p.tbX1,xw:p.xw}, S:wp.S, AR:wp.AR, mac:wp.mac*k, xmac:wp.xmac*k, cg1:wp.cg1*k, cg2:wp.cg2*k, Vh:X.Vh, Vv:X.Vv, lt:X.lt*100*k, lv:X.lv*100*k, Cnb:X.Cnb, CnbF:X.CnbF, CnbV:X.CnbV, strip:X.np.x*k, stripP:X.npP*k,
  gap:X.tailLiftGap*k, zS:X.zS*k, xq:X.xq*k, xTE:X.xTE*k, xH:X.xH*k, xV:X.xV*k, zF0:X.zF0*k, zTop:X.zTop*k, x1B:X.x1B*k, x0B:X.x0B*k, xSpH:X.xSpH*k, crH:Q.crH*k, crV:Q.crV*k, hgH:X.hgH*k, hgV:X.hgV*k, Zt:p.Zt*k, L:p.L*k, mTail:X.mTail, mParts:X.mParts.map(([n,m,x])=>[n,+m.toFixed(1),+(x*k).toFixed(1)]),
  fit:Object.fromEntries(Object.entries(Q.fit).map(([n,f])=>[n,[f.d.map(v=>+(v*10*SC).toFixed(1)),f.how]])),
  ail:AZ&&[AZ.y0*k,AZ.y1*k], kink:kinkY(p)*k, xw:p.xw*k, cr:wingChord(p,0)*k, zw:p.zw*k, inc:p.inc, wash:p.wash, foil:af.loop, W:p.W*k, H:p.H*k, rings:stations(p).map(x=>{const s=section(x,p), q=ring(s); let a=0,z0=1e9,z1=-1e9,y1=0; for(let i=0;i<q.length;i++){const [u,v]=q[i],[c,d]=q[(i+1)%q.length]; a+=u*d-c*v; z0=Math.min(z0,v); z1=Math.max(z1,v); y1=Math.max(y1,u);} return [NW(x,p)*k, Math.abs(a)/2*k*k, y1*k, z0*k, z1*k];}),
  boomY:p.boomY*k, boomX:[ti.xStart*k,ti.xEnd*k], zb:ti.zb*k, liftX:[ti.xF*k,ti.xR*k], pushD:p.pushD*k, trX:(p.trX-(+p.noseX||0))*k, trZ:trZ(p)*k, Mroot:LO.Mat(p.W/2), mass:p.mass, hsI:p.hsI,
  msgs:[...document.querySelectorAll('#fit .msg')].map(e=>[e.className,e.textContent]) }; };
'''
def tries(L, html=None):
    old = V.JS; V.JS = JS+old
    try:
        exe = sorted(pathlib.Path.home().glob('AppData/Local/ms-playwright/chromium_headless_shell-*/chrome-headless-shell-win64/chrome-headless-shell.exe'))
        h = (pathlib.Path(html) if html else V.REPO/'fuselage.html').read_text(encoding='utf8'); i = h.rindex('</script>'); h = h[:i]+JS+h[i:]
        with sync_playwright() as pw:
            b = pw.chromium.launch(headless=True, executable_path=str(exe[-1]) if exe else None, args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader']); out = []
            for o in L:
                pg = b.new_page()
                def local(r):
                    f = V.REPO/r.request.url.split('/', 3)[3].split('?')[0]
                    if f.name == 'fuselage.html': r.fulfill(body=h, content_type='text/html; charset=utf-8')
                    elif f.is_file(): r.fulfill(path=str(f))
                    else: r.fulfill(status=404, body='')
                pg.route('http://v3.local/**', local); pg.goto(V.URL, wait_until='commit', timeout=120000); pg.wait_for_function('typeof window.__try==="function" && !!window.__tail', timeout=120000)
                out.append(pg.evaluate('(o)=>window.__try(o)', o)); pg.close()
            b.close(); return out
    finally: V.JS = old
if __name__ == '__main__':
    R = tries(json.loads(sys.argv[1]))
    for r in R: print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k not in ('foil', 'rings', 'msgs')}, ensure_ascii=False))
    if len(sys.argv) > 2: json.dump(R, open(sys.argv[2], 'w', encoding='utf8'), ensure_ascii=False)
