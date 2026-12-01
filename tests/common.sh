# Shared functions of the tests of DRIMM (sourced by the scripts tests/*.sh).
# The programs are taken in $DRIMM_BIN and the data in $DRIMM_DATA (set by
# "make check"); by default, the src/ directory of the source tree.

here=$(cd "$(dirname "$0")" && pwd)
DRIMM_BIN=${DRIMM_BIN:-$here/../src}
DRIMM_DATA=${DRIMM_DATA:-$here/../src}
failures=0

# Work in a temporary directory (the programs write their output files in the
# current directory)
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cd "$workdir" || exit 1

# check_close NAME GOT EXPECTED TOLERANCE [relative]
# Compares two numbers; the tolerance is absolute, or relative with "relative".
check_close() {
  if awk -v g="$2" -v e="$3" -v t="$4" -v r="$5" 'BEGIN {
        d = g - e; if (d < 0) d = -d;
        s = (r == "relative") ? t * (e < 0 ? -e : e) : t;
        exit !(g != "" && d <= s) }'; then
    echo "PASS: $1 ($2)"
  else
    echo "FAIL: $1: got '$2', expected $3 (tolerance $4 $5)"
    failures=$((failures + 1))
  fi
}

# value_after LABEL FILE: number following "LABEL =" in FILE (e.g. "L =-66482.59")
value_after() {
  sed -n "s/^$1 *= *\([-0-9.eE+]*\).*/\1/p" "$2" | head -1
}

finish() {
  if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
  fi
  exit 0
}

# check NAME COMMAND...: the command (a test) must succeed
check() {
  check_name=$1; shift
  if "$@"; then
    echo "PASS: $check_name"
  else
    echo "FAIL: $check_name"
    failures=$((failures + 1))
  fi
}
