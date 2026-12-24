#!/bin/sh
# Independent verification of all 20 PGLib-OPF v23.07 exact-Q certificates (portable POSIX sh/bash/zsh, 4 workers).
set -eu
DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
cd "$DIR"
UP="${1:-_upstream_pglib_opf}"
PYTHON="${PYTHON:-python3}"

set -- \
  certs/case118_ieee__api_L2.json.gz \
  certs/case118_ieee__sad_L2.json.gz \
  certs/case57_ieee__api_L2.json.gz \
  certs/case24_ieee_rts__sad_L2.json.gz \
  certs/case30_as__api_L2.json.gz \
  certs/case30_ieee__sad_L2.json.gz \
  certs/case14_ieee__api_L2.json.gz \
  certs/case118_ieee__api_L1.json.gz \
  certs/case118_ieee__sad_L1.json.gz \
  certs/case57_ieee__api_L1.json.gz \
  certs/case24_ieee_rts__sad_L1.json.gz \
  certs/case30_as__api_L1.json.gz \
  certs/case30_ieee__sad_L1.json.gz \
  certs/case14_ieee__api_L1.json.gz \
  certs/case5_pjm__api_L2.json.gz \
  certs/case5_pjm__api_L1.json.gz \
  certs/case3_lmbd__api_L2.json.gz \
  certs/case3_lmbd_L2.json.gz \
  certs/case3_lmbd__api_L1.json.gz \
  certs/case3_lmbd_L1.json.gz

if [ "$#" -ne 20 ]; then
  echo "UNEXPECTED CERT COUNT: $#" >&2
  exit 1
fi
for f in "$@"; do
  if [ ! -f "$f" ]; then
    echo "MISSING $f" >&2
    exit 1
  fi
done

TMP="$(mktemp)"
SORTED="$(mktemp)"
trap 'rm -f "$TMP" "$SORTED"' EXIT
rc=0
printf '%s\n' "$@" | xargs -P 4 -n 1 "$PYTHON" -I -O -B verify_opf_sos.py "$UP" >"$TMP" || rc=$?
LC_ALL=C sort "$TMP" >"$SORTED"
cat "$SORTED"

passed="$(grep -c '^PASS ' "$SORTED" || true)"
rejected="$(grep -c '^REJECT ' "$SORTED" || true)"
distinct="$(awk '/^PASS / {print $2, $3}' "$SORTED" | sort -u | wc -l | tr -d ' ')"
if [ "$rc" -ne 0 ] || [ "$passed" -ne 20 ] || [ "$rejected" -ne 0 ] || [ "$distinct" -ne 20 ]; then
  echo "VERIFY_ALL FAILED: rc=$rc passed=$passed distinct=$distinct rejected=$rejected expected=20" >&2
  exit 1
fi
