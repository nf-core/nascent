#!/bin/bash
set -eu
export GROHMM_SCRIPT=$1
shift
printf 'arm\twall_s\tcpu_s\tpeak_kib\n' > metrics.tsv
for arm in stock cached; do
    GAMMA_ARM=$arm Rscript fit.R "$@" --outprefix "$arm" > "$arm.log"
    grep '^TRACE ' "$arm.log" > "$arm.trace"
    cat "$arm.metrics" >> metrics.tsv
done
python3 - <<'PY'
import filecmp
from pathlib import Path

outputs = ['tuning.csv'] if Path('stock.tuning.csv').exists() else ['transcripts.txt', 'final.transcripts.bed']
for suffix in ['trace', 'rds'] + outputs:
    if not filecmp.cmp('stock.' + suffix, 'cached.' + suffix, shallow=False):
        raise SystemExit('Gamma cache mismatch: ' + suffix)
PY
rm stock.rds cached.rds
