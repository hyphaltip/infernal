#!/bin/bash
# Fixture test for the CYK/Inside bifurcation loop and the inline log-sum.
#
# Runs cmsearch with the rnaseP model on 20 rnaseP sequences (which all hit)
# and compares the data rows of the --tblout table with an expected table.
# Header lines (command, directory, date) are ignored.
#
# Usage: fixture-rnaseP-hits.sh [path/to/cmsearch]
#   Default binary: ../src/cmsearch relative to this script.
#   Exit status 0 if the data rows match, 1 otherwise.
#
# To regenerate the expected table after an intentional change in results,
# run this script with --regenerate.
set -eu

here=$(cd "$(dirname "$0")" && pwd)
cmsearch=${1:-$here/../src/cmsearch}
if [ "${1:-}" = "--regenerate" ]; then
  cmsearch=$here/../src/cmsearch
  regen=1
else
  regen=0
fi

cm=$here/rnaseP-eubact.c.cm
fa=$here/rnaseP-hits-fixture.fa
expected=$here/rnaseP-hits-fixture.expected.tbl
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

"$cmsearch" --cpu 1 --tblout "$tmp/tbl.txt" -o "$tmp/stats.txt" "$cm" "$fa" > /dev/null

if [ "$regen" = 1 ]; then
  grep -v '^#' "$tmp/tbl.txt" > "$expected"
  echo "wrote $expected ($(wc -l < "$expected") rows)"
  exit 0
fi

if [ ! -f "$expected" ]; then
  echo "FAIL: expected table $expected not found" >&2
  exit 1
fi

if diff <(grep -v '^#' "$expected") <(grep -v '^#' "$tmp/tbl.txt") > "$tmp/diff.txt"; then
  echo "PASS: rnaseP-hits fixture matches ($(grep -c -v '^#' "$expected") hit rows)"
  exit 0
else
  echo "FAIL: rnaseP-hits fixture differs from expected:" >&2
  head -20 "$tmp/diff.txt" >&2
  exit 1
fi
