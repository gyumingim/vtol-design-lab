"""슬라이스 결과에서 공중에 뜬 자유 끝 찾기 -> out/air_ends.json. python ../runjob.py 14 air_ends.py <판 이름 일부>
한 붓 (이동 없이 이어 뽑는 줄) 마다 양 끝에서 안쪽으로 가며 바로 아래 층의 어떤 줄에서도 0.45 mm 넘게 떨어진 길이를 잼. 1.5 mm 넘게 떠 있는 끝 = 자유 끝. 섬 (붓 전체가 떠 있음) 도 따로 셈.
같은 층에서 먼저 뽑은 줄에 0.5 mm 안으로 붙은 끝은 '옆에 붙음' 으로 따로 셈 (벽에 이어 붙은 다리 줄)."""
import sys, json, collections, numpy as np; from scipy.spatial import cKDTree; pat = sys.argv.pop(1); sys.argv.append('__없는판__'); from fill_check import gcode, dens, HERE; import slice_all as S, zipfile, re
SKIP = ('Brim', 'Skirt', 'Support', 'Prime', 'Custom', 'Flush', 'Wipe'); LIM = 1.5; out = {}
for pl in S.PLATES:
    if pat not in pl: continue
    idn = {int(a): b for a, b in re.findall(r'identify_id="(\d+)" name="([^"]+)"', zipfile.ZipFile(HERE/f'3mf/{pl}.3mf').read('Metadata/slice_info.config').decode())}
    prev, cur, R, z0, n = {}, collections.defaultdict(list), [], None, 0
    def flush(z):
        global n
        for ob, P in cur.items():
            if ob in prev:
                done = []; tr = prev[ob]
                for f, q in P:
                    d = dens(q); n += 1
                    if np.linalg.norm(d[0]-d[-1]) > .6:      # 닫힌 고리는 끝이 없음 (섬만 봄)
                        far = tr.query(d)[0] > .45; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(d, axis=0), axis=1))]
                        if far.any():
                            same = cKDTree(np.vstack(done)) if done else None
                            for e, F, L, p in (('시작', far, s, d[0]), ('끝', far[::-1], s[-1]-s[::-1], d[-1])):
                                l = float(L[np.argmin(F)]) if not F.all() else float(s[-1])
                                if l > LIM: R.append(dict(part=idn.get(ob, ob), z=z, feat=f, end=e, mm=round(l, 1), island=bool(F.all()), beside=bool(same is not None and same.query(p)[0] < .5), at=[round(float(v), 1) for v in p]))
                    else:
                        far = tr.query(d)[0] > .45; far.all() and len(d) > 8 and R.append(dict(part=idn.get(ob, ob), z=z, feat=f, end='고리', mm=round(len(d)*.25, 1), island=True, beside=False, at=[round(float(v), 1) for v in d[0]]))
                    done.append(d)
            prev[ob] = cKDTree(np.vstack([dens(q) for _, q in P]))
        cur.clear()
    for z, f, ob, q in gcode(pl):
        if any(f.startswith(a) for a in SKIP): continue
        if z != z0: flush(z0); z0 = z
        P = cur[ob]
        if P and P[-1][0] == f and np.allclose(P[-1][1][-1], q[0], atol=1e-3): P[-1] = (f, np.vstack([P[-1][1], q[1:]]))
        else: P.append((f, q))
    flush(z0); free = [r for r in R if not r['beside']]; key = lambda rr: dict(collections.Counter((str(r['part']), r['feat'], '섬' if r['island'] else '자유 끝') for r in rr).most_common(20))
    print(pl, '붓', n, '뜬 끝', len(R), '그 가운데 옆에도 안 붙은 것', len(free)); [print('  ', k, v) for k, v in key(free).items()]
    for r in sorted(free, key=lambda r: -r['mm'])[:25]: print('    ', r)
    out[pl] = dict(paths=n, free=sorted(free, key=lambda r: -r['mm'])[:400], beside=len(R)-len(free))
F = HERE/'out/air_ends.json'; J = json.load(open(F, encoding='utf8')) if F.exists() else {}; J.update(out); json.dump(J, open(F, 'w', encoding='utf8'), ensure_ascii=False, indent=0)
