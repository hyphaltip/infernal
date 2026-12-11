#!/bin/bash
# Fixture tests for the CYK/Inside kernels (FastCYKScanHB and its IL/IR, bifurcation, clamp and
# bestr code), the greedy/optimal hit resolution, and the inline log-sum.
#
# Each case runs cmsearch and compares the data rows of the --tblout table with an expected
# table. Header lines (command, directory, date) are ignored. Scores in --tblout are rounded,
# so these tests cannot show bit-identity alone; see testsuite/cyk-bitexact.sh for that.
#
# Cases (label: fixture, model, options):
#   hits                  rnaseP-hits-fixture    rnaseP-eubact.c.cm   (default pipeline)
#   lowhit                rnaseP-lowhit-fixture  rnaseP-eubact.c.cm   (default pipeline)
#   lowhit_cyk            rnaseP-lowhit-fixture  rnaseP-eubact.c.cm   --cyk (CYK scores reported)
#   lowhit_cyk_nogreedy   rnaseP-lowhit-fixture  rnaseP-eubact.c.cm   --cyk --nogreedy (gamma path)
#   lowhit_cyk_nonull3    rnaseP-lowhit-fixture  rnaseP-eubact.c.cm   --cyk --nonull3
#   lowhit_cyk_glocal     rnaseP-lowhit-fixture  rnaseP-eubact.c.cm   --cyk -g (glocal: no local begins)
#   trna_cyk              tRNA-fixture          tRNA.c.cm            --cyk (10 tRNAs)
#   hits_cyk_iins         rnaseP-hits-fixture    rnaseP model built at test time with
#                                                 cmbuild --iins (informative insert emissions)
#                                                 --cyk
#
# Usage:
#   fixture-rnaseP-hits.sh [path/to/cmsearch]
#       Default binary: ../src/cmsearch relative to this script. cmbuild is looked for next to it
#       (or set CMBUILD). Exit status 0 if all cases match, 1 otherwise.
#   fixture-rnaseP-hits.sh --regenerate [path/to/cmsearch]
#       Rewrites the expected tables from the given binary. Use only after an intentional change
#       in results, and check the diff in git before committing.
set -eu

here=$(cd "$(dirname "$0")" && pwd)
regen=0
if [ "${1:-}" = "--regenerate" ]; then regen=1; shift; fi
cmsearch=${1:-$here/../src/cmsearch}
cmbuild=${CMBUILD:-$(dirname "$cmsearch")/cmbuild}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# informative-insert model, built from the rnaseP alignment at test time
if ! "$cmbuild" --iins -F "$tmp/rnaseP-iins.c.cm" "$here/rnaseP-eubact.sto" > /dev/null 2> "$tmp/cmbuild.err"; then
  echo "FAIL: cmbuild --iins failed:" >&2; cat "$tmp/cmbuild.err" >&2; exit 1
fi

# calibrate the informative-insert model (E-values need lambda/mu); short, fixed-seed run
cmcalibrate=$(dirname "$cmsearch")/cmcalibrate
if ! "$cmcalibrate" --cpu 1 -L 0.05 --seed 42 --noforecast "$tmp/rnaseP-iins.c.cm" > /dev/null 2> "$tmp/cmcalibrate.err"; then
  echo "FAIL: cmcalibrate failed:" >&2; cat "$tmp/cmcalibrate.err" >&2; exit 1
fi

rnap="$here/rnaseP-eubact.c.cm"
trna="$here/tRNA.c.cm"
iins="$tmp/rnaseP-iins.c.cm"
hits="$here/rnaseP-hits-fixture.fa"
lowhit="$here/rnaseP-lowhit-fixture.fa"

# label | fixture | model | options | expected table
cases="
hits|$hits|$rnap||$here/rnaseP-hits-fixture.expected.tbl
lowhit|$lowhit|$rnap||$here/rnaseP-lowhit-fixture.expected.tbl
lowhit_cyk|$lowhit|$rnap|--cyk|$here/rnaseP-lowhit-fixture.cyk.expected.tbl
lowhit_cyk_nogreedy|$lowhit|$rnap|--cyk --nogreedy|$here/rnaseP-lowhit-fixture.cyk_nogreedy.expected.tbl
lowhit_cyk_nonull3|$lowhit|$rnap|--cyk --nonull3|$here/rnaseP-lowhit-fixture.cyk_nonull3.expected.tbl
lowhit_cyk_glocal|$lowhit|$rnap|--cyk -g|$here/rnaseP-lowhit-fixture.cyk_glocal.expected.tbl
trna_cyk|$here/tRNA-fixture.fa|$trna|--cyk|$here/tRNA-fixture.cyk.expected.tbl
hits_cyk_iins|$hits|$iins|--cyk|$here/rnaseP-hits-fixture.cyk_iins.expected.tbl
"

status=0
echo "$cases" > "$tmp/cases.txt"
while IFS='|' read -r label fa model opts expected; do
  [ -z "$label" ] && continue
  # run; keep stderr so failures are reported, and save it as the cell dump when CYKDUMP_DIR is set
  err="$tmp/$label.err"
  # shellcheck disable=SC2086
  if ! "$cmsearch" --cpu 1 $opts --tblout "$tmp/$label.tbl" -o "$tmp/$label.stats" "$model" "$fa" > /dev/null 2> "$err"; then
    echo "FAIL: $label: cmsearch failed:" >&2; head -5 "$err" >&2; status=1; continue
  fi
  if [ -n "${CYKDUMP_DIR:-}" ]; then mkdir -p "$CYKDUMP_DIR"; cp "$err" "$CYKDUMP_DIR/$label.dump"; fi

  if [ "$regen" = 1 ]; then
    grep -v '^#' "$tmp/$label.tbl" > "$expected" || true
    echo "wrote $expected ($(wc -l < "$expected") rows)"
    continue
  fi

  if [ ! -f "$expected" ]; then
    echo "FAIL: $label: expected table $expected not found" >&2
    status=1
    continue
  fi

  if diff <(grep -v '^#' "$expected") <(grep -v '^#' "$tmp/$label.tbl") > "$tmp/$label.diff"; then
    echo "PASS: $label matches ($(grep -c -v '^#' "$expected" || true) hit rows)"
  else
    echo "FAIL: $label differs from expected:" >&2
    head -20 "$tmp/$label.diff" >&2
    status=1
  fi
done < "$tmp/cases.txt"
exit $status
