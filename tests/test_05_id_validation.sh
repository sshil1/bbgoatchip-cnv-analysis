#!/usr/bin/env bash
# Regression test: 05_sra_fetch_align_one.sh must reject unsafe sample IDs
# before it creates or deletes anything. Run: bash tests/test_05_id_validation.sh
set -u
S="$(cd "$(dirname "$0")/.." && pwd)/comparative_n79/scripts/05_sra_fetch_align_one.sh"
fail=0
for bad in '' '../x' 'a b' 'a;b' '$(id)' '.*' 'a/b' '-rf'; do
  out=$(bash "$S" "$bad" 2>&1); rc=$?
  if [ $rc -ne 2 ] || ! grep -q 'invalid sample ID' <<<"$out"; then
    echo "FAIL: ID '$bad' rc=$rc out=$out"; fail=1
  fi
done
# the destructive rm -rf calls must be quoted
if grep -nE 'rm -rf \$[A-Za-z]' "$S"; then echo "FAIL: unquoted rm -rf"; fail=1; fi
[ $fail -eq 0 ] && echo "PASS: 05 ID validation and quoted rm -rf"
exit $fail
