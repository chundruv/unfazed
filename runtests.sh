#!/bin/bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

if [[ -d "$ROOT_DIR/.venv/bin" ]]; then
    export PATH="$ROOT_DIR/.venv/bin:$PATH"
fi

echo "running functional tests:"
bash test/func/unfazed_snv_test.sh
bash test/func/unfazed_sv_test.sh
echo "finished functional tests"

echo "running unit tests:"
pytest test/unit
echo "finished unit tests"

echo "running golden comparisons:"
bash test/golden/compare.sh
echo "finished golden comparisons"
