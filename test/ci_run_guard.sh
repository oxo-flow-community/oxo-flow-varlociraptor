#!/usr/bin/env bash
# CI guard for test/run.sh: run it with pipefail, tee its combined output, and
# fail closed if it (a) exits non-zero, (b) never prints a final "PASS" line,
# or (c) reports any dependency/test skip.
# Optional $1 overrides the script to run (used by the CI guard self-test).
set -euo pipefail
SCRIPT=${1:-./test/run.sh}
LOG=${2:-/tmp/varlo-test-run.log}
"$SCRIPT" 2>&1 | tee "$LOG"
grep -q '^PASS$' "$LOG"
if grep -inE 'skipped|(^|[[:space:]])skip:' "$LOG"; then
    echo "unexpected test skip in CI test run" >&2
    exit 1
fi
