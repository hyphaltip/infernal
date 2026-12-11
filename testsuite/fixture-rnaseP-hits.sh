#!/bin/bash
# Fixture tests for the CYK/Inside kernels (FastCYKScanHB bifurcation and IL/IR loops)
# and the inline log-sum.
#
# Each case runs cmsearch with the rnaseP model and compares the data rows of the
# --tblout table with an expected table. Header lines (command, directory, date) are ignored.
#
#   rnaseP-hits-fixture     20 rnaseP sequences, all hit (hit-rich path, default pipeline)
#   rnaseP-lowhit-fixture    5 rnaseP sequences + 15 seeded random decoys (low-hit path,
#                            default pipeline)
#   rnaseP-lowhit-fixture    same sequences with --cyk, which reports the CYK scores of
#     (cyk)                  FastCYKScanHB directly instead of the Inside scores, so changes
#                            to the CYK kernel show up even when they would not change which
#                            sequences pass the filter
#
# Usage:
#   fixture-rnaseP-hits.sh [path/to/cmsearch]
#       Default binary: ../src/cmsearch relative to this script.
#       Exit status 0 if all cases match, 1 otherwise.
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

# case label, fixture name, extra cmsearch options (may be empty)
cases="
hits|rnaseP-hits-fixture|
lowhit|rnaseP-lowhit-fixture|
lowhit_cyk|rnaseP-lowhit-fixture|--cyk
"

status=0
echo "$cases" | while IFS='|' read -r label name opts; do
  [ -z "$label" ] && continue
  fa=$here/$name.fa
  if [ "$label" = "hits" ] || [ "$label" = "lowhit" ]; then
    expected=$here/$name.expected.tbl
  else
    expected=$here/$name.cyk.expected.tbl
  fi
  # shellcheck disable=SC2086
  "$cmsearch" --cpu 1 $opts --tblout "$tmp/$label.tbl" -o "$tmp/$label.stats" "$cm" "$fa" > /dev/null

  if [ "$regen" = 1 ]; then
    grep -v '^#' "$tmp/$label.tbl" > "$expected" || true
    echo "wrote $expected ($(wc -l < "$expected") rows)"
    continue
  fi

  if [ ! -f "$expected" ]; then
    echo "FAIL: $label: expected table $expected not found" >&2
    echo fail > "$tmp/status"
    continue
  fi

  if diff <(grep -v '^#' "$expected") <(grep -v '^#' "$tmp/$label.tbl") > "$tmp/$label.diff"; then
    echo "PASS: $label matches ($(grep -c -v '^#' "$expected" || true) hit rows)"
  else
    echo "FAIL: $label differs from expected:" >&2
    head -20 "$tmp/$label.diff" >&2
    echo fail > "$tmp/status"
  fi
done
[ -f "$tmp/status" ] && exit 1
exit 0
