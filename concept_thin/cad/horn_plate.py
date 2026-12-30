"""혼 네 개만 담은 작은 판: 서보 하나 시험용 (서보 뚜껑, 피토 꽂이를 안 기다리게). python cad/runjob.py 15 cad/horn_plate.py -> cad/horn_plate/8_혼.3mf, slice.json
wingtail/slice_all.py 를 그대로 불러 쓴다 (같은 STL, 같은 설정, 같은 프리셋). 그쪽 파일은 안 바꾼다. 검사 전에는 뽑지 않는다."""
import sys, json, pathlib, pickle, zipfile, hashlib, datetime, re
H = pathlib.Path(__file__).resolve().parent; W = H/'wingtail'; O = H/'horn_plate'; O.mkdir(exist_ok=True); sys.path.insert(0, str(W)); import slice_all as s
s.WK = W/'out/slice_horn'; s.WK.mkdir(parents=True, exist_ok=True); T = '8_혼'; N = [r for r in s.PLATES['7_작은것'] if r[0].startswith('HORN')]; assert len(N) == 4
s.build(N, pickle.load(open(W/'out/air.pkl', 'rb')), s.project(), s.WK/f'{T}.in.3mf', T); o = s.WK/f'{T}.3mf'; o.unlink(missing_ok=True)
r = s.cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', o.name, f'{T}.in.3mf']); assert o.exists(), (r.stdout+r.stderr)[-700:]
g = s.gcode_net.run(o)[0]; i = zipfile.ZipFile(o).read('Metadata/slice_info.config').decode(); b = o.read_bytes(); (O/f'{T}.3mf').write_bytes(b); sha = lambda x: hashlib.sha256(x).hexdigest()
J = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), sha256=sha(b), plate_g=g['weight'], net_g=g['net'], min=round(int(re.search(r'key="prediction" value="(\d+)"', i).group(1))/60), warn=re.findall(r'<warning [^>]*msg="([^"]*)"', i), parts={k: v['g'] for k, v in g['parts'].items()}, stl={n: sha((W/f'stl/{n}.stl').read_bytes()) for n, _ in N}, settings=N[0][1], status='2026-12-31 독립 검사 통과한 파일은 sha256 5384e3ee. 다시 만들면 다시 검사')
(O/'slice.json').write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8'); print(json.dumps(J, ensure_ascii=False))
