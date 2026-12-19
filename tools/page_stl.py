"""fuselage.html 의 STL 버튼을 창 없는 브라우저에서 눌러 받은 바이트를 그대로 저장 (v2 / v3_src 를 만든 방법과 같음).
쓰는 법: python tools/page_stl.py <저장 폴더> [fuselage.html 경로]
- 저장 이름 = v2 파일 이름 (01_..., 02_... 등). 왼쪽 (-Y거울) 은 오른쪽 STL 의 Y 를 뒤집고 감김을 바꾼 사본.
- 페이지 파일은 안 고침. 페이지가 three.js / manifold 를 인터넷에서 받음."""
import sys, json, base64, pathlib, struct, time
import numpy as np
from playwright.sync_api import sync_playwright
REPO = pathlib.Path(__file__).resolve().parent.parent
HOOK = r'''
window.__dl=[]; const _c=HTMLAnchorElement.prototype.click;
HTMLAnchorElement.prototype.click=function(){ if(this.href&&this.href.startsWith('blob:')){ const n=this.download; fetch(this.href).then(r=>r.arrayBuffer()).then(b=>{ let s='', u=new Uint8Array(b); for(let i=0;i<u.length;i+=32768) s+=String.fromCharCode.apply(null,u.subarray(i,i+32768)); window.__dl.push([n,btoa(s)]); }); return; } return _c.call(this); };
'''
# 버튼 -> (페이지 이름 앞부분, v2 이름). 거울 = 왼쪽 사본도 만듦
MAP = [('stl', 'fuselage_', '01_몸통_한덩어리_x0.75.stl', None),
       ('stlw', 'wing_b', '02_날개_오른쪽(+Y)_x0.75.stl', '02_날개_왼쪽(-Y거울)_x0.75.stl'),
       ('stla', 'aileron_', '03_에일러론_오른쪽(+Y)_x0.75.stl', '03_에일러론_왼쪽(-Y거울)_x0.75.stl'),
       ('stla', 'wing_servo_pocket', '04_날개_서보주머니_음수_오른쪽(+Y)_x0.75.stl', '04_날개_서보주머니_음수_왼쪽(-Y거울)_x0.75.stl'),
       ('stlh', 'cut_pocket', '05_몸통_바닥홈+나사구멍+뚜껑자리_음수_x0.75.stl', None),
       ('stlp', 'plate_', '06_타공판_x0.75.stl', None),
       ('stlt', 'lid_', '10_뚜껑_x0.75.stl', None),
       ('stlhs', 'tail_conv_stab_half', '11_수평꼬리_반쪽_오른쪽(+Y)_x0.75.stl', '12_수평꼬리_반쪽_왼쪽(-Y거울)_x0.75.stl'),
       ('stlfl', 'tail_conv_fin_lower', '13_수직꼬리+러더_x0.75.stl', None),
       ('stlcb', 'tail_conv_fairing_main', '15_꼬리페어링_본체_x0.75.stl', None),
       ('stlcn', 'tail_conv_fairing_CUTS', '18_꼬리페어링_파낼곳_음수_x0.75.stl', None),
       ('stlfw', 'nose_motor_mount_plug', '19_코_모터받침플러그_PETG_x0.75.stl', None),
       ('stll', 'leg_front_pair', '07_다리_앞_한벌_PLA100_x0.75.stl', None),
       ('stll', 'leg_rear_pair', '08_다리_뒤_한벌_PLA100_x0.75.stl', None),
       ('stll', 'leg_rail', '09_다리_레일_2개_PETG_x0.75.stl', None),
       ('stlcb', 'tail_conv_fairing_nose', '14_꼬리페어링_앞덮개_x0.75.stl', None),
       ('stlcb', 'tail_servo_lid_elevator', '16_꼬리서보덮개_엘리베이터_x0.75.stl', None),
       ('stlcb', 'tail_servo_lid_rudder', '17_꼬리서보덮개_러더_x0.75.stl', None)]
EXTRA = []
def mirror_stl(b):
    """Y 뒤집기 + 감김 바꾸기 (둘째·셋째 꼭짓점 맞바꿈). 법선은 y 만 뒤집음."""
    n = struct.unpack_from('<I', b, 80)[0]; a = np.frombuffer(b, dtype=np.uint8, offset=84, count=n*50).reshape(n, 50).copy()
    f = a[:, :48].copy().view('<f4').reshape(n, 12); f[:, 1::3] *= -1
    v2 = f[:, 6:9].copy(); f[:, 6:9] = f[:, 9:12]; f[:, 9:12] = v2
    a[:, :48] = f.view(np.uint8).reshape(n, 48); return b[:84]+a.tobytes()
def export(dst, html_path=None):
    dst = pathlib.Path(dst); dst.mkdir(parents=True, exist_ok=True)
    hp = pathlib.Path(html_path) if html_path else REPO/'fuselage.html'
    exe = sorted(pathlib.Path.home().glob('AppData/Local/ms-playwright/chromium_headless_shell-*/chrome-headless-shell-win64/chrome-headless-shell.exe'))
    with sync_playwright() as pw:
        br = pw.chromium.launch(headless=True, executable_path=str(exe[-1]) if exe else None, args=['--use-angle=swiftshader', '--enable-unsafe-swiftshader'])
        pg = br.new_page(); pg.add_init_script(HOOK)
        def local(r):
            f = REPO/r.request.url.split('/', 3)[3].split('?')[0]
            if f.name == 'fuselage.html': r.fulfill(path=str(hp), content_type='text/html; charset=utf-8')
            elif f.is_file(): r.fulfill(path=str(f))
            else: r.fulfill(status=404, body='')
        pg.route('http://v3.local/**', local)
        pg.goto('http://v3.local/fuselage.html', wait_until='commit', timeout=120000)
        pg.wait_for_function('!!window.__tail && typeof window.__stlGeos==="function"', timeout=120000); time.sleep(3)
        ids = sorted({m[0] for m in MAP} | set(EXTRA))
        for i in ids: pg.evaluate(f'document.getElementById("{i}").click()')
        last, same = -1, 0
        for _ in range(480):                       # 꼬리 페어링은 manifold (wasm) 를 받아 늦게 나옴 -> 개수가 6 초 동안 안 바뀌면 끝
            n = pg.evaluate('window.__dl.length'); same = same+1 if n == last else 0; last = n
            if n >= len(MAP) and same >= 12: break
            time.sleep(0.5)
        dl = pg.evaluate('window.__dl'); msgs = pg.evaluate('[...document.querySelectorAll("#fit .msg")].map(e=>[e.className,e.textContent])')
        br.close()
    raw = {n: base64.b64decode(b) for n, b in dl}
    out = {}
    for _, pre, name, mname in MAP:
        k = [n for n in raw if n.startswith(pre)]
        if len(k) != 1: print('못 찾음/여럿', pre, k); continue
        out[name] = raw[k[0]]
        if mname: out[mname] = mirror_stl(raw[k[0]])
    for n, b in out.items(): (dst/n).write_bytes(b)
    left = sorted(set(raw) - {k for _, pre, _, _ in MAP for k in raw if k.startswith(pre)})
    for n in left: (dst/('_page_'+n)).write_bytes(raw[n])
    json.dump(msgs, open(dst/'_msgs.json', 'w', encoding='utf8'), ensure_ascii=False, indent=0)
    print('저장', len(out), '+ 나머지', left)
    return out, msgs
if __name__ == '__main__':
    export(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
