#!/bin/bash
# Bit-exact check of the banded CYK kernel (FastCYKScanHB) between two builds.
#
# Both cmsearch binaries must be built with -DCM_CYKDUMP, which makes FastCYKScanHB print every
# matrix cell with %a (the exact binary value) on stderr. This script runs the fixture cases
# (testsuite/fixture-rnaseP-hits.sh) with each binary and requires the two cell dumps to be
# identical, byte for byte. This is stronger than the rounded --tblout comparison.
#
# The truncated outside kernel (cm_TrOutsideAlignHB, used by cmalign) has its own dump under the same
# flag: it prints every filled J/L/R/T outside cell. cmalign runs on the tRNA fixture, with the
# cmalign binary next to each cmsearch.
#
# Usage: cyk-bitexact.sh ref_cmsearch new_cmsearch [cmbuild]
#   cmbuild defaults to the one next to new_cmsearch (used for the informative-insert case).
# Exit status 0 if every case's dump is identical and non-empty, 1 otherwise.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
ref=$1; new=$2
export CMBUILD=${3:-$(dirname "$new")/cmbuild}
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT

CYKDUMP_DIR="$d/ref" bash "$here/fixture-rnaseP-hits.sh" "$ref" > /dev/null 2>&1 || true
CYKDUMP_DIR="$d/new" bash "$here/fixture-rnaseP-hits.sh" "$new" > /dev/null 2>&1 || true

# cmalign (truncated outside dump): same tRNA model and fixture for both builds
mkdir -p "$d/ref" "$d/new"
"$(dirname "$ref")/cmalign" --cpu 1 -o /dev/null "$here/tRNA.c.cm" "$here/tRNA-fixture.fa" 2> "$d/ref/align_tRNA.dump" || true
"$(dirname "$new")/cmalign" --cpu 1 -o /dev/null "$here/tRNA.c.cm" "$here/tRNA-fixture.fa" 2> "$d/new/align_tRNA.dump" || true

status=0
n=0
for f in "$d"/ref/*.dump; do
  name=$(basename "$f")
  n=$((n+1))
  if [ ! -s "$d/new/$name" ]; then echo "FAIL: $name missing or empty in new build" >&2; status=1; continue; fi
  if cmp -s "$f" "$d/new/$name"; then
    echo "PASS: $name identical ($(wc -l < "$f") lines)"
  else
    echo "FAIL: $name differs (first differences):" >&2
    diff "$f" "$d/new/$name" | head -10 >&2
    status=1
  fi
done
[ "$n" -gt 0 ] || { echo "FAIL: no dumps produced" >&2; status=1; }
exit $status
