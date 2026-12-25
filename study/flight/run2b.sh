#!/bin/bash
# 바꾼 순서: T1 T2 -> 탐색 c a b -> T5b T3p T6 -> F7
cd "$(dirname "$0")"; export PYTHONUTF8=1 AERO_DB="$(cygpath -w "$PWD/_work_db.json")"; L=results2/log.txt; echo "START2 $(date) $(sha1sum _work_db.json)" >> $L
r() { echo "===== $1 $(date +%H:%M:%S)" >> $L; .venv/Scripts/python "${@:2}" >> $L 2>&1 || echo "STOP2 $1" >> $L; bash commit.sh "Flight round 3: $1" "" >> $L 2>&1; }
r T1 tests2.py T1; r T2 tests2.py T2; r explore_c explore.py c; r explore_a explore.py a; r explore_b explore.py b; r T5b tests2.py T5b; r T3p tests2.py T3p; r T6 tests2.py T6; r F7 landing.py; echo "ALLDONE2 $(date +%H:%M:%S)" >> $L
