#!/bin/bash
# Runs every part of record_modules.R, four at a time.
#   R_LIBS=<library with scDAPP> bash tests/compare/record_all.sh <object> <outdir> [parts...]
# milo_paired needs a miloR with the December 2026 fix; set MILO_LIB to a library that has it.
export OBJECT="$1" OUT="$2"; shift 2
parts=("$@"); [ ${#parts[@]} -eq 0 ] && parts=(EdgeR-LRT EdgeR-QLF DESeq2 composition wilcox milo Dream pathways milo_paired)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p "$OUT"
one() {
  [ "$1" = milo_paired ] && [ -n "$MILO_LIB" ] && export R_LIBS="$MILO_LIB:$R_LIBS"
  Rscript tests/compare/record_modules.R "$OBJECT" "$OUT" "$1" > "$OUT/$1.log" 2>&1; echo "$1 exit $?"
}
export -f one
printf '%s\n' "${parts[@]}" | xargs -P 4 -n 1 bash -c 'one "$0"'
grep -hE " rows, [0-9]+ columns" "$OUT"/*.log
