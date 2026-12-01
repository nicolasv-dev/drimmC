#!/bin/sh
# Help of the four programs: -h prints the help, with the version of configure.ac
# ($DRIMM_VERSION, set by "make check"), and returns 0; without any argument the
# help is printed as a usage error (exit code 1). DRIMM 2.7 returned 1 for -h and
# printed the version 2.7 hard-coded in the sources.
. "$(dirname "$0")/common.sh"

for prog in DRIMM PVALUEdmm PROBAword PROBAlength; do
  "$DRIMM_BIN/$prog" -h > h.log 2>&1
  check "$prog -h returns 0" test $? -eq 0
  if [ -n "$DRIMM_VERSION" ]; then
    check "$prog -h prints the version $DRIMM_VERSION" grep -qF "DRIMM v$DRIMM_VERSION" h.log
  fi
  "$DRIMM_BIN/$prog" > none.log 2>&1
  check "$prog without argument returns 1" test $? -eq 1
done

# A bad option argument is an error with the exit code 1 (2.7: exit(-1), i.e. 255)
"$DRIMM_BIN/PROBAword" -w acgt -pos x > bad.log 2>&1
check "PROBAword -pos x returns 1" test $? -eq 1
"$DRIMM_BIN/PROBAlength" -w x > bad.log 2>&1
check "PROBAlength -w x returns 1" test $? -eq 1

# The help gives the range of -pos
for prog in PROBAword PROBAlength; do
  "$DRIMM_BIN/$prog" -h > h.log 2>&1
  check "$prog -h gives the range of -pos" grep -q "0 <= in <= out <= L-w" h.log
done

finish
