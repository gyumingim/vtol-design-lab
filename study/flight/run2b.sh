#!/bin/bash
# run2.sh 가 끝난 뒤 못 돈 T1 T2 를 돌림
cd "$(dirname "$0")"; export PYTHONUTF8=1 AERO_DB="$(cygpath -w "$PWD/_work_db.json")"; L=results2/log.txt; until grep -q ALLDONE $L; do sleep 10; done
for n in T1 T2; do .venv/Scripts/python tests2.py $n >> $L 2>&1 || { echo "STOP2 $n" >> $L; continue; }; bash commit.sh "Flight round 3: $n (fresh seeds)" "" >> $L 2>&1; done; echo "ALLDONE2 $(date +%H:%M:%S)" >> $L
