#!/bin/sh
# Image smoke test: every tool the pipeline calls and every Python package bin/ imports.
set -eu
ps --version >/dev/null
bash --version >/dev/null
python --version
liftOver 2>&1 | grep -q 'liftOver - Move annotations'
python -c "import numpy, pandas, scipy"
echo "smoke ok"
