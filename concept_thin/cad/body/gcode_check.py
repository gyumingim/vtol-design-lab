"""3mf 속 G-code 에서 층마다 나온 양을 보고 보강 자리가 정말 찼는지, 발 가운데가 정말 비었는지 확인. python gcode_check.py -> out/gcode.json"""
import zipfile, re, json, pathlib, collections
H = pathlib.Path(__file__).resolve().parent; A = 3.14159*1.75**2/4
def layers(f, box=None):      # 층 높이 -> 나온 부피 mm3 (box = x0, x1, y0, y1 안만. 줄의 끝점으로만 나누므로 box 가장자리는 조금 흐림)
    z = zipfile.ZipFile(f); g = z.read(next(n for n in z.namelist() if n.endswith('.gcode'))).decode('utf8', 'ignore'); o = collections.defaultdict(float); Z = X = Y = 0.
    for l in g.splitlines():
        if l.startswith('; Z_HEIGHT:'): Z = float(l.split(':')[1])
        elif l[:2] in ('G1', 'G2', 'G3'):
            m = dict(re.findall(r'([XYE])(-?[\d.]+)', l)); X, Y = float(m.get('X', X)), float(m.get('Y', Y)); e = float(m.get('E', 0))
            if e > 0 and ('X' in m or 'Y' in m) and (box is None or box[0] < X < box[1] and box[2] < Y < box[3]): o[round(Z, 2)] += e*A
    return o
S = json.load(open(H/'out/slice.json', encoding='utf8')); R = {}
m = lambda o, a, b: round(sum(v for k, v in o.items() if a <= k < b)/max(1, sum(a <= k < b for k in o))/.2)      # 층 넓이 mm2
o = layers(H/'3mf/8_안장.3mf'); R['안장 두 개, 층 넓이 mm2'] = {'빈 자리 (y -65~-55)': m(o, 32, 42), '볼트 줄 (y -44~-38)': m(o, 53, 59), '가운데 (y -5~5)': m(o, 92, 102), '볼트 줄 (y 38~44)': m(o, 135, 141)}
c = S['11_발_마개']['z_c']['B10']; o = layers(H/'3mf/11_발_마개.3mf', (c[0]-15, c[0]+15, c[1]-15, c[1]+15)); R['발, 층 넓이 mm2 (z 0 = 글라이드 위)'] = {'바닥 (z 0.4~1.8)': m(o, .4, 1.8), '핀 자리 (z 2.5~4)': m(o, 2.5, 4), '찌그러지는 자리 (z 9~16)': m(o, 9, 16), '윗판 (z 19.4~20.6)': m(o, 19.4, 20.6), '봉 속 (z 24~33)': m(o, 24, 33)}
json.dump(R, open(H/'out/gcode.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(json.dumps(R, ensure_ascii=False, indent=1))
