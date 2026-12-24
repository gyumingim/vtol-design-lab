"""fuselage.html 에서 v3 에 필요한 치수를 읽어 온다 (페이지 파일은 안 고침, 창 없는 브라우저).
단위: 실제 mm (= 페이지 설계 cm x 10 x SC). 좌표 = STL 좌표: x 뒤로(코끝 0), y 오른쪽, z 위."""
import json, sys, pathlib
from playwright.sync_api import sync_playwright
REPO = pathlib.Path(__file__).resolve().parent.parent
URL = 'http://v3.local/fuselage.html'
JS = r'''
const INS=[-0.2,0,3,3.15,5.15,9];   // 몸통 단면을 안쪽으로 줄인 선 (mm, 음수 = 바깥)
window.__v3=()=>{ const p=effW(hwP(P)), k=10*SC, sp=sparPos(p,p.sparX/100), pn=sparPos(p,p.pinX/100), kY=kinkY(p),
  yO=kY+(p.b/2-kY)*p.oSparF/100, A=sparAt(p,kY+0.5,sp.x), B=sparAt(p,yO,sp.x), ti=lastTail.info, hwp=section(pn.x,p).hw;
 return { SC, sparD:p.sparD*k, sparX:sp.x*k, sparZ:sp.z*k, sparEnd:p.sparL/2*k, sparTh:sp.th*k,
  oSparD:p.oSparD*k, oA:[A.x*k,kY*k,A.z*k], oB:[B.x*k,yO*k,B.z*k], oThA:A.th*k, oThB:B.th*k,
  pinD:RZ(0.6)*k, pinX:pn.x*k, pinZ:pn.z*k, pinY0:(hwp-1.2)*k, pinY1:(hwp+5.0)*k, bodyHalfW:p.W/2*k,
  boomD:p.boomD*k, boomY:p.boomY*k, boomZ:ti.zb*k, boomX0:ti.xStart*k, boomX1:ti.xEnd*k, liftX:[ti.xF*k,ti.xR*k],
  jointLen:6*k,
  tail:{x1T:ti.X.x1B*k, spHx:ti.X.xSpH*k, zS:ti.X.zS*k, spVx:ti.X.xSpV*k, hgH:ti.X.hgH*k, hgV:ti.X.hgV*k, half:p.hsB/2*k, zTop:ti.X.zTop*k, xTE:ti.X.xTE*k, svE:ti.X.Q.xsE*k, svR:ti.X.Q.xsR*k, Vh:ti.X.Vh, Vv:ti.X.Vv},   // 12-20: 꼬리 구멍·봉·서보 자리 (검사·3D 보기가 손값 대신 씀)
  L:p.L*k, tbIn:p.tbIn*k, trZ:trZ(p)*k, plugDX:NW(0,p)*k, bat:[p.batL*k,p.batW*k,p.batH*k], batX0:window.__dbg.BAT.x0*k, batZ0:(window.__dbg.BAT.z0+p.wall)*k,
  wall:p.wall*k, insets:INS, rings:stations(p).map(x=>{ const s=section(x,p); return [NW(x,p)*k, INS.map(w=>ring(insetSec(s,w/k)).map(q=>[+(q[0]*k).toFixed(5),+(q[1]*k).toFixed(5)]))]; }), jointWall:RZ(0.4)*k, dih:p.dih, wash:p.wash, b:p.b*k, cr:p.cr*k }; };
'''
def read():
    """같은 페이지 + 같은 JS 면 저장해 둔 값을 씀 (12-24: 창 없는 브라우저가 CPU 를 다 써서 한 번만 염). 지우려면 임시 폴더의 vtol_page_*.json."""
    import hashlib, tempfile
    h = hashlib.md5((REPO/'fuselage.html').read_bytes()+b''.join(f.read_bytes() for f in sorted(REPO.glob('*.js')))+JS.encode('utf8')).hexdigest(); c = pathlib.Path(tempfile.gettempdir())/f'vtol_page_{h}.json'
    if c.exists(): return json.loads(c.read_text(encoding='utf8'))
    d = _read(); c.write_text(json.dumps(d), encoding='utf8'); return json.loads(c.read_text(encoding='utf8'))
def _read():
    import psutil; me = psutil.Process(); old = me.cpu_affinity(), me.nice(); me.cpu_affinity([0, 1, 2, 3]); me.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)      # 12-24 브라우저가 코어를 다 쓰지 않게 (자식이 물려받음)
    try: return _read_page()
    finally: me.cpu_affinity(old[0]); me.nice(old[1])
def _read_page():
    exe = sorted(pathlib.Path.home().glob('AppData/Local/ms-playwright/chromium_headless_shell-*/chrome-headless-shell-win64/chrome-headless-shell.exe'))
    html = (REPO/'fuselage.html').read_text(encoding='utf8')
    i = html.rindex('</script>'); html = html[:i] + JS + html[i:]      # 메모리에서만 덧붙임
    with sync_playwright() as pw:
        b = pw.chromium.launch(headless=True, executable_path=str(exe[-1]) if exe else None,
                               args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        pg = b.new_page(); pg.add_init_script('window.requestAnimationFrame=f=>setTimeout(()=>f(performance.now()),2000)')      # 3D 그리기는 2초에 한 번만
        def local(r):
            f = REPO/r.request.url.split('/', 3)[3].split('?')[0]
            if f.name == 'fuselage.html': r.fulfill(body=html, content_type='text/html; charset=utf-8')
            elif f.is_file(): r.fulfill(path=str(f))
            else: r.fulfill(status=404, body='')
        pg.route('http://v3.local/**', local)
        pg.goto(URL, wait_until='commit', timeout=120000); pg.wait_for_function('typeof window.__v3==="function" && !!window.__tail', timeout=120000)
        d = pg.evaluate('window.__v3()'); b.close()
    return d
if __name__ == '__main__':
    d = read(); json.dump(d, open(sys.argv[1], 'w'), indent=1) if len(sys.argv) > 1 else print(json.dumps(d, indent=1))
