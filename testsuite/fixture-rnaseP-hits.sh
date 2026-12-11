#!/bin/bash
# Fixture tests for the CYK/Inside kernels (FastCYKScanHB bifurcation and IL/IR loops)
# and the inline log-sum.
#
# Two fixtures are run with the rnaseP model, and the data rows of the --tblout
# table are compared with an expected table:
#   rnaseP-hits-fixture.fa     20 rnaseP sequences, all of which hit (hit-rich path)
#   rnaseP-lowhit-fixture.fa   5 rnaseP sequences + 15 seeded random decoys (low-hit path)
# Header lines (command, directory, date) are ignored.
#
# Usage:
#   fixture-rnaseP-hits.sh [path/to/cmsearch]
#       Default binary: ../src/cmsearch relative to this script.
#       Exit status 0 if all fixtures match, 1 otherwise.
#   fixture-rnaseP-hits.sh --regenerate [path/to/cmsearch]
#       Rewrites the expected tables from the given binary. Use only after an
#       intentional change in results, and check the diff in git before committing.
set -eu

here=$(cd "$(dirname "$0")" && pwd)
regen=0
if [ "${1:-}" = "--regenerate" ]; then regen=1; shift; fi
cmsearch=${1:-$here/../src/cmsearch}
cm=$here/rnaseP-eubact.c.cm
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

status=0
for name in rnaseP-hits-fixture rnaseP-lowhit-fixture; do
  fa=$here/$name.fa
  expected=$here/$name.expected.tbl
  "$cmsearch" --cpu 1 --tblout "$tmp/$name.tbl" -o "$tmp/$name.stats" "$cm" "$fa" > /dev/null

  if [ "$regen" = 1 ]; then
    grep -v '^#' "$tmp/$name.tbl" > "$expected" || true
    echo "wrote $expected ($(wc -l < "$expected") rows)"
    continue
  fi

  if [ ! -f "$expected" ]; then
    echo "FAIL: $name: expected table $expected not found" >&2
    status=1
    continue
  fi

  if diff <(grep -v '^#' "$expected") <(grep -v '^#' "$tmp/$name.tbl") > "$tmp/$name.diff"; then
    echo "PASS: $name matches ($(grep -c -v '^#' "$expected" || true) hit rows)"
  else
    echo "FAIL: $name differs from expected:" >&2
    head -20 "$tmp/$name.diff" >&2
    status=1
  fi
done
exit $status
