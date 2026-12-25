#!/bin/bash
# Runs the test files side by side. Give part of a name to run only those: bash tests/run_tests.sh view parser
# JOBS: number of files at the same time (6). MILO_LIB: a library with the fixed miloR, for the tests of paired Milo.
[ -n "$MILO_LIB" ] && export R_LIBS="$MILO_LIB:$R_LIBS"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 LOGS=$(mktemp -d)
one() {
  Rscript -e "suppressMessages(devtools::test(filter = '^$1\$', reporter = 'summary', stop_on_failure = TRUE))" > "$LOGS/$1" 2>&1
  code=$?; echo "$([ $code = 0 ] && echo ok || echo FAILED)  $1"; [ $code = 0 ] || grep -vE "imbalance|^$|Loading|Attaching" "$LOGS/$1" | tail -25 | cut -c1-200; return $code
}
export -f one
files=$(ls tests/testthat/test-*.R | sed 's#.*/test-##; s#\.R$##')
[ $# -gt 0 ] && files=$(echo "$files" | grep -E "$(IFS='|'; echo "$*")")
echo "$files" | xargs -P "${JOBS:-6}" -n 1 bash -c 'one "$0"'
