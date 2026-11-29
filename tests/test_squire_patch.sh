#!/usr/bin/env bash
# Regression test for the SQuIRE Count.py awk bug that patch_squire.py fixes.
#
#   ./tests/test_squire_patch.sh
#
# Stock code:   awk 'FNR==NR{a[$4]++;next}!a[$4]{print $0}' dupe first
# Patched code: awk 'FILENAME==ARGV[1]{...}' dupe first
set -euo pipefail
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Two mates of one read, all uniquely mapped.
printf 'chr1\t100\t150\tr1/1\t255\t+\nchr1\t200\t250\tr1/2\t255\t+\n' > "$tmp/first"
: > "$tmp/empty"

stock=$(awk 'FNR==NR{a[$4]++;next}!a[$4]{print $0}' "$tmp/empty" "$tmp/first" | wc -l)
if [ "$stock" -ne 0 ]; then
    echo "FAIL: stock pattern was expected to drop every line, kept $stock"
    exit 1
fi

fixed=$(awk 'FILENAME==ARGV[1]{a[$4]++;next}!a[$4]{print $0}' "$tmp/empty" "$tmp/first" | wc -l)
if [ "$fixed" -ne 2 ]; then
    echo "FAIL: patched pattern kept $fixed lines, expected 2"
    exit 1
fi

# With a non-empty dupe file the two patterns must agree exactly.
printf 'chr1\t100\t150\tr1/1\t255\t+\nchr1\t900\t950\tr1/1\t255\t+\n' > "$tmp/dupe"
a=$(awk 'FNR==NR{a[$4]++;next}!a[$4]{print $0}' "$tmp/dupe" "$tmp/first" | wc -l)
b=$(awk 'FILENAME==ARGV[1]{a[$4]++;next}!a[$4]{print $0}' "$tmp/dupe" "$tmp/first" | wc -l)
if [ "$a" -ne "$b" ]; then
    echo "FAIL: patterns disagree on a non-empty first file: $a vs $b"
    exit 1
fi

# The shipped patcher must still target that exact replacement.
grep -q 'BUG = "FNR==NR"' workflow/scripts/patch_squire.py
grep -q 'FIX = "FILENAME==ARGV\[1\]"' workflow/scripts/patch_squire.py

echo "PASS"
