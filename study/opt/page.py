"""RESULT.md -> 혼자 열리는 index.html. python page.py"""
import re, base64, html, pathlib
H = pathlib.Path(__file__).resolve().parent; o = []; tb = []; ls = None
inl = lambda s: re.sub(r'`(.+?)`', r'<code>\1</code>', re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', html.escape(s)))
def flush():
    global tb, ls
    if tb:
        r = [[c.strip() for c in x.strip('|').split('|')] for x in tb]; al = ['r' if c.endswith(':') else '' for c in r[1]]; row = lambda q, t: '<tr>'+''.join(f'<{t} class="{a}">{inl(c)}</{t}>' for c, a in zip(q, al))+'</tr>'; o.append('<div class="t"><table>'+row(r[0], 'th')+''.join(row(q, 'td') for q in r[2:])+'</table></div>'); tb = []
    if ls: o.append(f'</{ls}>'); ls = None
for x in (H/'RESULT.md').read_text(encoding='utf8').splitlines():
    if x.startswith('|'):
        if not tb: flush()
        tb.append(x); continue
    m = re.match(r'(- |\d+\. )(.*)', x)
    if m:
        k = 'ul' if m[1] == '- ' else 'ol'
        if ls != k: flush(); o.append(f'<{k}>'); ls = k
        o.append(f'<li>{inl(m[2])}</li>'); continue
    flush(); i = re.match(r'!\[\]\((.+)\)', x); h = re.match(r'(#+) (.*)', x)
    if i: o.append(f'<img alt="{ {"span": "날개폭별 거리와 시간 차이", "limits": "날개폭별 제약", "options": "묶음과 싼 방법 비교"}[pathlib.Path(i[1]).stem] }" src="data:image/png;base64,{base64.b64encode((H/i[1]).read_bytes()).decode()}">')
    elif h: o.append(f'<h{len(h[1])}>{inl(h[2])}</h{len(h[1])}>')
    elif x.strip(): o.append(f'<p>{inl(x)}</p>')
flush()
(H/'index.html').write_text('<!DOCTYPE html><html lang="ko"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>형상 최적화 결과</title><style>body{font:16px/1.65 "Malgun Gothic",sans-serif;color:#191919;background:#fff;max-width:960px;margin:0 auto;padding:24px 18px}h1{font-size:26px}h2{font-size:20px;margin-top:36px}img{max-width:100%}.t{overflow-x:auto}table{border-collapse:collapse;font-size:14px;margin:10px 0}th,td{border-bottom:1px solid #ddd;padding:6px 10px;text-align:left}.r{text-align:right}th{background:#f5f5f5}</style>'+'\n'.join(o)+'</html>', encoding='utf8')
