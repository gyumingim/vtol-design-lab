"""읽어보기의 판 목록 (무게·시간) 을 3mf 슬라이스 값으로 씀 (손으로 옮기면 틀림). python tools/readme_plates.py <출력 폴더> [3mf 가 없을 때 볼 다른 출력 폴더]
메모 (괄호 속 출력 안내) 는 아래 NOTE 에만 적음."""
import sys, re, zipfile, pathlib, datetime; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_3mf as K
NOTE = {('PLA_2_날개', 0): '옛 날개 1 이니 뽑지 말 것. 새 날개 1 은 날개 4·5 새 파일과 함께 다시 묶음', ('PLA_0_먼저_재료시편', 0): '맨 먼저', ('PLA_1_몸통', 4): '뒤 멈춤 꽂는 판 손잡이가 좌우 둘로 바뀜', ('PLA_4_뚜껑_타공판_다리', 0): '뚜껑은 새것만. 타공판은 밑면 접시 자리가 있는 것을 이미 뽑았으면 그대로 씀', ('PLA_4_뚜껑_타공판_다리', 2): '짐 달 때만', ('PLA_5_붐허브_관고리', 3): '피토를 산 뒤, 날개 4 새 파일과 함께', **{('PLA_2_날개', i): '뽑지 말고 새 파일을 기다릴 것 (서보 자리 고치는 중)' for i in (3, 4, 5)}, **{('PLA_3_에일러론_꼬리', i): '뽑지 말고 새 파일을 기다릴 것 (서보·경첩 자리 고치는 중)' for i in (0, 1, 2)}}
def plates(f):
    s = zipfile.ZipFile(f).read('Metadata/slice_info.config').decode('utf8'); return [(float(re.search(r'key="weight" value="([\d.]+)"', q)[1]), int(re.search(r'key="prediction" value="(\d+)"', q)[1])) for q in re.findall(r'<plate>.*?</plate>', s, re.S)]
def main():
    d = pathlib.Path(sys.argv[1]); alt = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else None; L = []; OLD = (d/'읽어보기.txt').read_text(encoding='utf-8-sig').split('\n')
    for n, (mat, pl) in K.JOBS.items():
        f = d/f'3mf/{n}.3mf'; new = f.exists()
        if not new: f = alt/f'3mf/{n}.3mf' if alt else f
        if not f.exists(): L += [l for l in OLD if l.startswith(f'   {n} / 판')] or [f'   {n}: 3mf 없음']; continue      # 파일이 없으면 예전 줄을 그대로 둠
        q = plates(f); assert len(q) == len(pl), (n, len(q), len(pl)); day = datetime.datetime.fromtimestamp(f.stat().st_mtime).strftime('%m-%d')
        for i, ((g, s), (t, *_)) in enumerate(zip(q, pl)): m = round(s/60); L.append(f'   {n} / 판 {i+1} {t}: {g:.1f} g, {m//60}시간 {m%60}분 (' + (f'{day} 새 파일' if new else '바탕화면 폴더에 있던 것 그대로') + (', '+NOTE[n, i] if NOTE.get((n, i)) else '') + ')')
    r = d/'읽어보기.txt'; b = r.read_bytes(); cr = b'\r\n' in b; T = b.decode('utf-8-sig').replace('\r\n', '\n').split('\n'); k = [i for i, l in enumerate(T) if re.match(r'   (PLA|PETG)_\d\S* (/ 판|: 3mf)', l) or re.match(r'   (PLA|PETG)_\d\S*: 3mf 없음', l)]; assert k and k[-1]-k[0] == len(k)-1, k
    T[k[0]:k[-1]+1] = L; s = '\n'.join(T); r.write_bytes(b'\xef\xbb\xbf'+(s.replace('\n', '\r\n') if cr else s).encode('utf8')); print('\n'.join(L))
if __name__ == '__main__': main()
