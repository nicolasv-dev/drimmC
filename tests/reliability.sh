#!/bin/sh
# Reliability and availability of the linear model of order 1 fitted to the
# phage lambda genome, with the working states {a, c} (s1 = 2). The values agree
# with the R package drimmR (functions reliability() and availability(), with the
# same initial laws: uniform on the working states for the reliability, uniform on
# all the states for the availability) up to the printed digits.
. "$(dirname "$0")/common.sh"

"$DRIMM_BIN/DRIMM" -Poly -deg 1 -order 1 -a "$DRIMM_DATA/dna.alpha" -s "$DRIMM_DATA/lambda.fa" \
  -out lambda -R 2 0 10 -A 2 0 10 > /dev/null 2>&1

check_trace() {   # check_trace NAME FILE "expected values at the steps 0..10"
  i=0
  for e in $3; do
    got=$(awk -v k="$i" '$1 == k {print $2}' "$2")
    check_close "$1 at step $i" "$got" "$e" 1e-5 relative
    i=$((i + 1))
  done
}

check_trace "reliability" lambda.trace_R_0_2_0_10.out \
  "1 0.493123 0.243137 0.11988 0.0591076 0.0291434 0.0143694 0.00708493 0.00349328 0.00172239 0.000849243"
check_trace "availability" lambda.trace_A_0_2_0_10.out \
  "0.5 0.4679 0.47623 0.476649 0.476646 0.476643 0.476643 0.476643 0.476644 0.476644 0.476644"

finish
