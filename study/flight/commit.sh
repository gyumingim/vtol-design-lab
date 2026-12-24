#!/bin/bash
# bash commit.sh "메시지" "[F] 줄"  : 내 파일만 커밋 + push
cd "$(dirname "$0")/../.."; T=$(date +%H:%M); [ -n "$2" ] && echo "- 12-25 $T [F] $2" >> study/PROGRESS.md
git add study/flight study/PROGRESS.md && git commit -q -m "$1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- study/flight study/PROGRESS.md; git push -q || { git pull -q --rebase --autostash && git push -q; }; git log --oneline -1; git status -sb | head -3
