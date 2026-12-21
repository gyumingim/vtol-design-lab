"""results_2m/span_sweep.json -> v3_3d/span_sweep.html (SVG 꺾은선, 외부 라이브러리 없음). python tools/span_sweep_page.py"""
import json, pathlib, html
ROOT = pathlib.Path(__file__).resolve().parent.parent
R = json.loads((ROOT/'results_2m/span_sweep.json').read_text(encoding='utf8')); rows = R['rows']; old = R['검산']['예전1425_그기체']['계산']
VERDICT = (ROOT/'results_2m/span_sweep_verdict.txt').read_text(encoding='utf8').strip().split('\n')
# (제목, 단위, 값 함수, 띠 함수 또는 None, 예전 기체 값, 기준선 (값, 글), 근거, 좋은 쪽)
M = [
 ('실속 속도 (낮을수록 전환 쉬움)', 'km/h', lambda r: r['실속kmh'], lambda r: (r['실속kmh_CL15'], r['실속kmh']), old['실속kmh'], None, '계산 (CLmax 1.2, 띠 = 1.5 까지)', '↓'),
 ('순항 속도 (실속 × 1.3)', 'km/h', lambda r: r['순항kmh'], lambda r: (r['순항kmh_CL15'], r['순항kmh']), old['순항kmh'], None, '계산', ''),
 ('전체 무게', 'kg', lambda r: r['무게kg'], lambda r: tuple(r['무게_5_95']), old['무게kg'], None, '2000 = 순무게, 다른 폭 = 비례 추정', '↓'),
 ('날개 1 m² 당 무게', 'kg/m²', lambda r: r['날개하중'], None, old['날개하중'], None, '계산', '↓'),
 ('호버 시간 (5200 mAh 의 80 %)', '분', lambda r: r['호버분'], None, old['호버분'], None, '추정 (모터 표 보간)', '↑'),
 ('호버 전류', 'A', lambda r: r['호버A'], None, old['호버A'], None, '추정', '↓'),
 ('리프트 추력/무게 (스로틀 80 %)', '배', lambda r: r['TW80'], None, old['TW80'], (2.0, '2.0'), '계산 (모터 표)', '↑'),
 ('고정익 순항 L/D', '', lambda r: r['고정익']['가운데']['LD순항'], lambda r: (r['고정익']['나쁜쪽']['LD순항'], r['고정익']['좋은쪽']['LD순항']), None, None, '추정 (저항 쌓기, 띠 = 가정 흔듦)', '↑'),
 ('고정익만 날 때 시간 (순항 속도, 리프트 끔)', '분', lambda r: r['고정익']['가운데']['순항분'], lambda r: (r['고정익']['나쁜쪽']['순항분'], r['고정익']['좋은쪽']['순항분']), None, None, '추정 (효율 0.55)', '↑'),
 ('고정익 순항 전력', 'W', lambda r: r['고정익']['가운데']['순항전력W'], None, None, None, '추정', '↓'),
 ('필요한 무게추 (붐 앞 끝)', 'g', lambda r: r['무게추g'], None, None, None, '계산 (95 % 무게중심이 뒤 한계 2.8 mm 앞)', '↓'),
 ('정적 여유 (무게추 넣은 뒤)', '%', lambda r: r['정적여유'], None, old['정적여유'], (8, '8 %'), '계산 (AVL 중립점)', ''),
 ('수평 꼬리 폭', 'mm', lambda r: r['tail']['hsB_mm'], None, 405, None, '계산 (Vh 0.499 유지)', '↓'),
 ('수직 꼬리 높이', 'mm', lambda r: r['tail']['vfH_mm'], None, 210, None, '계산 (Vv 0.0334 유지)', '↓'),
 ('스파 응력 2.5 g (나쁜 쪽, 바깥 관)', 'MPa', lambda r: r['스파_2p5g_안덜음']['바깥'], lambda r: (r['스파_2p5g_덜어줌']['바깥'], r['스파_2p5g_안덜음']['바깥']), None, (200, '허용 200'), '손 계산 (띠 = 날개 무게 덜어 줌)', '↓'),
 ('스파 응력 2.5 g (나쁜 쪽, 안쪽 관)', 'MPa', lambda r: r['스파_2p5g_안덜음']['안쪽'], lambda r: (r['스파_2p5g_덜어줌']['안쪽'], r['스파_2p5g_안덜음']['안쪽']), None, (200, '허용 200'), '손 계산', '↓'),
 ('보관 길이 (날개 + 접은 팔)', 'mm', lambda r: r['보관_날개팔mm'], None, 714, None, '2000 실측 + 반폭 차이', '↓'),
 ('폭 따라 바뀌는 출력물 무게', 'g', lambda r: r['출력_폭따라_g'], None, None, None, '추정 (2000 판 x 비례)', '↓'),
 ('폭 따라 바뀌는 출력물 시간', '시간', lambda r: r['출력_폭따라_h'], None, None, None, '추정', '↓'),
]
fm = lambda v: f'{v:.0f}' if abs(v) >= 100 else f'{v:.1f}' if abs(v) >= 10 else f'{v:.2f}'
X0, X1 = 1350, 2250; Wd, Ht, PL, PR, PT, PB = 300, 170, 44, 10, 12, 26
def chart(t, u, fn, band, ov, ref, src, good):
    xs = [r['span'] for r in rows]; ys = [fn(r) for r in rows]; bs = [band(r) for r in rows] if band else []
    vals = ys+[v for b in bs for v in b]+([ov] if ov is not None else [])+([ref[0]] if ref else []); lo, hi = min(vals), max(vals); pad = (hi-lo)*.12 or 1; lo, hi = lo-pad, hi+pad
    X = lambda v: PL+(v-X0)/(X1-X0)*(Wd-PL-PR); Y = lambda v: PT+(hi-v)/(hi-lo)*(Ht-PT-PB); s = []
    for k in range(5):
        v = lo+(hi-lo)*k/4; s.append(f'<line x1="{PL}" x2="{Wd-PR}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" class="g"/><text x="{PL-4}" y="{Y(v)+3:.1f}" class="ax" text-anchor="end">{fm(v)}</text>')
    for v in (1400, 1600, 1800, 2000, 2200): s.append(f'<text x="{X(v):.1f}" y="{Ht-8}" class="ax" text-anchor="middle">{v}</text>')
    if ref: s.append(f'<line x1="{PL}" x2="{Wd-PR}" y1="{Y(ref[0]):.1f}" y2="{Y(ref[0]):.1f}" class="ref"/><text x="{Wd-PR-2}" y="{Y(ref[0])-3:.1f}" class="reft" text-anchor="end">{ref[1]}</text>')
    if bs: s.append('<polygon class="band" points="'+' '.join(f'{X(x):.1f},{Y(b[1]):.1f}' for x, b in zip(xs, bs))+' '+' '.join(f'{X(x):.1f},{Y(b[0]):.1f}' for x, b in reversed(list(zip(xs, bs))))+'"/>')
    s.append('<polyline class="ln" points="'+' '.join(f'{X(x):.1f},{Y(y):.1f}' for x, y in zip(xs, ys))+'"/>')
    for x, y in zip(xs, ys):
        c = 'now' if x == 2000 else 'was' if x == 1425 else 'pt'; s.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="{4.5 if c != "pt" else 2.6}" class="{c}"><title>{x} mm: {fm(y)} {u}</title></circle>')
    if ov is not None: s.append(f'<circle cx="{X(1425):.1f}" cy="{Y(ov):.1f}" r="5.5" class="old"><title>예전 1425 기체 그대로: {fm(ov)} {u}</title></circle>')
    y20 = ys[[r['span'] for r in rows].index(2000)]; y14 = ys[[r['span'] for r in rows].index(1425)]
    return f'<div class="card"><h3>{html.escape(t)} <small>{u}</small></h3><div class="nums">1425: <b>{fm(y14)}</b>{f" (예전 기체 {fm(ov)})" if ov is not None else ""} · 2000: <b class="o">{fm(y20)}</b></div><svg viewBox="0 0 {Wd} {Ht}">{"".join(s)}</svg><div class="src">{html.escape(src)}</div></div>'
cols = [('날개폭', lambda r: f"{r['span']}"), ('무게 kg', lambda r: f"{r['무게kg']:.2f}"), ('kg/m²', lambda r: f"{r['날개하중']:.1f}"), ('실속', lambda r: f"{r['실속kmh']:.0f}"), ('순항', lambda r: f"{r['순항kmh']:.0f}"),
        ('호버 A / 분', lambda r: f"{r['호버A']:.1f} / {r['호버분']:.1f}"), ('T/W 100/80', lambda r: f"{r['TW100']:.2f} / {r['TW80']:.2f}"), ('L/D (추정)', lambda r: f"{r['고정익']['가운데']['LD순항']:.1f}"),
        ('고정익 분 (추정)', lambda r: f"{r['고정익']['가운데']['순항분']:.0f} ({r['고정익']['나쁜쪽']['순항분']:.0f}~{r['고정익']['좋은쪽']['순항분']:.0f})"), ('수평 꼬리', lambda r: f"{r['tail']['hsB_mm']:.0f}×{r['tail']['hsC_mm']:.0f}"),
        ('수직 꼬리', lambda r: f"{r['tail']['vfH_mm']:.0f}×{r['tail']['vfC_mm']:.0f}"), ('Vh / Vv', lambda r: f"{r['tail']['Vh']:.3f} / {r['tail']['Vv']:.4f}"), ('무게추 g', lambda r: f"{r['무게추g']}"),
        ('정적 여유 %', lambda r: f"{r['정적여유']:.1f} ({r['정적여유95']:.1f})"), ('스파 MPa 안/밖 (나쁜 쪽)', lambda r: f"{r['스파_2p5g_안덜음']['안쪽']:.0f} / {r['스파_2p5g_안덜음']['바깥']:.0f}"),
        ('스파 3.8 g 안/밖/봉', lambda r: f"{r['스파_3p8g_안덜음']['안쪽']:.0f} / {r['스파_3p8g_안덜음']['바깥']:.0f} / {r['스파_3p8g_안덜음']['봉']:.0f}"), ('러더 조각 높이', lambda r: f"{r['tail']['러더조각높이mm']:.0f}"), ('보관 mm', lambda r: f"{r['보관_날개팔mm']:.0f} / {r['보관_몸통꼬리mm']:.0f}"), ('출력 g / 시간', lambda r: f"{r['출력_폭따라_g']:.0f} / {r['출력_폭따라_h']:.0f}")]
tb = '<tr>'+''.join(f'<th>{c}</th>' for c, _ in cols)+'</tr>'+''.join('<tr'+(' class="hl"' if r['span'] in (1425, 2000) else '')+'>'+''.join(f'<td>{fn(r)}</td>' for _, fn in cols)+'</tr>' for r in rows)
ck = R['검산']; a, b = ck['예전1425_그기체'], ck['지금2000']
ckt = '<tr><th></th><th>무게 kg</th><th>실속</th><th>순항</th><th>호버 분</th><th>T/W 100</th><th>kg/m²</th><th>정적 여유 %</th></tr>'
ckt += '<tr><td>예전 1425 계산 / 알려진 값</td>'+''.join(f"<td>{a['계산'][k]:.{d}f} / {a['알려진값'].get(k, '-')}</td>" for k, d in (('무게kg', 2), ('실속kmh', 1), ('순항kmh', 1), ('호버분', 1), ('TW100', 2), ('날개하중', 1)))+f"<td>{a['계산']['정적여유']:.1f} / 9.8</td></tr>"
ckt += '<tr><td>지금 2000 계산 / 알려진 값</td>'+''.join(f"<td>{b['계산'][k]:.{d}f} / {b['알려진값'].get(k, '-')}</td>" for k, d in (('무게kg', 2), ('실속kmh', 1), ('순항kmh', 1), ('호버분', 1), ('TW100', 2)))+f"<td>{next(r['날개하중'] for r in rows if r['span']==2000):.1f} / 16.1</td><td>{b['계산']['정적여유']:.1f} / 11.7 (12-21, 대칭 코 뒤. 12-20 값 11.9)</td></tr>"
page = f'''<!DOCTYPE html><html lang="ko"><head><meta charset="utf-8"><title>날개폭별 비교</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:14px/1.5 system-ui,"Malgun Gothic",sans-serif;margin:16px;color:#1d2433;background:#fafbfc}} h1{{font-size:20px;margin:0 0 6px}} .v{{background:#fff;border-left:4px solid #e8710a;padding:8px 12px;margin:8px 0 14px}} .v p{{margin:3px 0}}
.lg{{font-size:12px;color:#555;margin-bottom:10px}} .lg i{{display:inline-block;width:10px;height:10px;border-radius:50%;margin:0 3px 0 10px;vertical-align:-1px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:10px}} .card{{background:#fff;border:1px solid #e3e6ea;border-radius:6px;padding:8px 10px}} .card h3{{font-size:13px;margin:0}} .card small{{color:#777;font-weight:400}}
.nums{{font-size:12px;color:#444}} .o{{color:#c25e00}} .src{{font-size:11px;color:#888}} svg{{width:100%;height:auto;display:block}}
.g{{stroke:#eef0f3}} .ax{{font-size:9px;fill:#888}} .ln{{fill:none;stroke:#2f6fd1;stroke-width:2}} .band{{fill:#2f6fd1;opacity:.13}} .pt{{fill:#2f6fd1}} .now{{fill:#e8710a;stroke:#fff;stroke-width:1.5}} .was{{fill:#5b6576;stroke:#fff;stroke-width:1.5}} .old{{fill:none;stroke:#5b6576;stroke-width:1.5;stroke-dasharray:2 2}}
.ref{{stroke:#c62828;stroke-dasharray:4 3}} .reft{{font-size:9px;fill:#c62828}} table{{border-collapse:collapse;background:#fff;font-size:12px;margin-top:6px}} td,th{{border:1px solid #e3e6ea;padding:3px 6px;text-align:right;white-space:nowrap}} th{{background:#f2f4f7}} tr.hl td{{background:#fff6ec}}
.wrap{{overflow-x:auto}} h2{{font-size:15px;margin:18px 0 4px}} ul{{margin:4px 0;padding-left:18px;font-size:12px;color:#444}}</style></head><body>
<h1>날개폭별 비교 (1400~2200 mm)</h1><div class="v">{''.join(f"<p>{html.escape(t)}</p>" for t in VERDICT)}</div>
<div class="lg">가로축 = 날개폭 mm.<i style="background:#e8710a"></i>2000 (지금)<i style="background:#5b6576"></i>1425 (같은 규칙)<i style="border:1.5px dashed #5b6576"></i>예전 1425 기체 그대로<i style="background:#2f6fd1;opacity:.25;border-radius:0"></i>추정 범위</div>
<div class="grid">{''.join(chart(*m) for m in M)}</div>
<h2>표</h2><div class="wrap"><table>{tb}</table></div>
<h2>검산 (알려진 두 점)</h2><div class="wrap"><table>{ckt}</table></div>
<ul><li>같은 규칙: 시위 204, 꼬리 자리 2000 그대로 (75 mm 뒤), Vh 0.499 · Vv 0.0334 가 되게 꼬리 크기만 바꿈, 몸통 3·4 벽 2줄, 대칭 코. 그래서 규칙 1425 는 예전 1425 기체 (꼬리 작음, Vh 0.454) 와 다름.</li>
<li>2000 이외의 무게는 2000 순무게에서 길이·넓이 비로 어림 (추정). 고정익 값 (L/D, 시간, 전력) 은 모두 추정 (저항을 잰 적 없음).</li>
<li>만든 시각 {R['made']} · 도구 {R['tool']} (커밋 {R['git']}) · 결과 results_2m/span_sweep.json</li></ul></body></html>'''
(ROOT/'v3_3d/span_sweep.html').write_text(page, encoding='utf8'); print('저장 v3_3d/span_sweep.html')
