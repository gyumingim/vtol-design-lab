#!/bin/bash
# 2차 판정 (PREREG 6절). 조각마다 커밋. 진행 = results2/log.txt
cd "$(dirname "$0")"; export PYTHONUTF8=1; PY=.venv/Scripts/python; [ "$1" = keep ] || cp ../aero/aero_db.json _work_db.json; export AERO_DB="$(cygpath -w "$PWD/_work_db.json")"; mkdir -p results2; L=results2/log.txt; echo "START $(date) $(sha1sum _work_db.json)" >> $L
for n in T1 T2 T3 T4 T5a T2lo T2hi T2v T5b T3p T6; do $PY tests2.py $n >> $L 2>&1 || { echo "STOP $n" >> $L; continue; }; bash commit.sh "Flight round 2: $n (fresh seeds)" "" >> $L 2>&1; done
echo "===== F7 $(date +%H:%M:%S)" >> $L; $PY landing.py >> $L 2>&1 || echo "STOP F7" >> $L; bash commit.sh "Flight round 2: landing loads for 4 deg cant" "" >> $L 2>&1; echo "ALLDONE $(date +%H:%M:%S)" >> $L
