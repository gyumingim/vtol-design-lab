#!/bin/bash
# Run a CAD script on the laptop instead of this PC.  bash lap.sh WORKSPACE script.py [args]   (call it from the script's folder)
# WORKSPACE = body | joints | wing | layout (own copy per agent). Sends changed files, runs, brings new files back. Not for Bambu slicing.
# Uses Windows ssh, so a WSL restart does not cut it.
# The link is slow (about 0.4 MB/s): use it for long builds and checks, not for short jobs.
set -e -o pipefail; W=$1; shift; ROOT=$(cd "$(dirname "$0")/../.." && pwd); REL=$(realpath --relative-to="$ROOT" "$PWD"); H=a3162@100.76.94.7
export MSYS_NO_PATHCONV=1; S="/c/Windows/System32/OpenSSH/ssh.exe -o BatchMode=yes -o ConnectTimeout=15 $H"; R="C:/Users/a3162/vtol_cad/$W"
ST="$LOCALAPPDATA/vtol_cad_slots"; mkdir -p "$ST"; ST=$(cygpath -u "$ST")/lap_$W; touch "$ST.new"
[ -f "$ST" ] && N="-newer $ST" || N=""
cd "$ROOT"; export LC_ALL=C.UTF-8; find concept_thin tools $(ls results_2m/*.json) \( -name __pycache__ -o -name 3mf -o -name parts -o -name slice \) -prune -o -type f $N ! -name '*.png' ! -name '*.3mf' ! -name '*.gcode' -print0 > /tmp/lap_$W.lst
$S "cmd /c if not exist C:\\Users\\a3162\\vtol_cad\\$W mkdir C:\\Users\\a3162\\vtol_cad\\$W" </dev/null
tar czf - --format=pax --null -T /tmp/lap_$W.lst | $S "tar --options hdrcharset=UTF-8 -xzf - -C $R"; mv "$ST.new" "$ST"
rc=0; $S "cd /d C:\\Users\\a3162\\vtol_cad\\$W && type nul > .stamp && cd $(echo "$REL" | tr / '\\') && set PYTHONUTF8=1&& C:\\Users\\a3162\\vtol_cad\\venv\\Scripts\\python.exe C:\\Users\\a3162\\vtol_cad\\runjob_l.py 0 $*" </dev/null || rc=$?
$S "cd /d C:\\Users\\a3162\\vtol_cad\\$W && tar --format=pax -czf - --newer-mtime-than .stamp --exclude __pycache__ --exclude .stamp --exclude slice concept_thin" </dev/null | tar --warning=no-unknown-keyword -xzf - ; echo "lap: exit $rc"; exit $rc
