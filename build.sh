#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1797336000
export FORCE_SOURCE_DATE=1
mkdir -p build
for step in 1 2 3; do
    nice -n 17 pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build trace-lift.tex >build/tex.log || { tail -30 build/tex.log; exit 1; }
done
if grep -Ei 'overfull|underfull|warning|^!' build/tex.log; then
    echo 'TeX diagnostics above require review.' >&2
    exit 1
fi
grep 'Output written' build/tex.log
cp build/trace-lift.pdf trace-lift.pdf
nice -n 17 pdftotext -layout trace-lift.pdf build/trace-lift.txt
nice -n 17 python3 -B - <<'PY'
from pathlib import Path
for i,page in enumerate(Path('build/trace-lift.txt').read_text().split('\f')):
    if page.strip():
        lines=[a.strip() for a in page.splitlines() if a.strip()]
        print(i+1,len(page),' '.join(lines[1].split())[:58], '...', ' '.join(lines[-2].split())[-50:])
PY
