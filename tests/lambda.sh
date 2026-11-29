#!/bin/sh
# Estimation of drifting Markov models on the phage lambda genome (48502 bp).
# The log-likelihood, AIC and BIC of the polynomial model of order 1 and degree 1
# agree with the R package drimmR (same estimator, computed independently); the
# other values are reference values of DRIMM 2.7 (regression tests).
. "$(dirname "$0")/common.sh"

seq="$DRIMM_DATA/lambda.fa"
alpha="$DRIMM_DATA/dna.alpha"

# Polynomial drift, order 1, degree 1
"$DRIMM_BIN/DRIMM" -Poly -deg 1 -order 1 -a "$alpha" -s "$seq" -out poly -L -AIC -BIC > poly.log 2>&1
check_close "Poly k=1 d=1: log-likelihood" "$(value_after L poly.log)" -66482.5902 1e-3
check_close "Poly k=1 d=1: AIC" "$(value_after AIC poly.log)" 133013.1804 1e-3
check_close "Poly k=1 d=1: BIC" "$(value_after BIC poly.log)" 133224.1251 1e-3

# The configuration file gives back the same model (log-likelihood of the
# sequence under the reloaded model; the file keeps 8 digits)
"$DRIMM_BIN/DRIMM" -cf poly.config_0.out -a "$alpha" -out reload -l "$seq" > reload.log 2>&1
check_close "Poly reloaded with -cf: log-likelihood" \
  "$(sed -n 's/.*: l *= *\([-0-9.eE+]*\).*/\1/p' reload.log | head -1)" -66482.5902 1e-2

# Softmax drift (maximum likelihood), order 2, degree 3
"$DRIMM_BIN/DRIMM" -Softmax -deg 3 -order 2 -a "$alpha" -s "$seq" -out softmax -L -BIC > softmax.log 2>&1
check_close "Softmax k=2 d=3: log-likelihood" "$(value_after L softmax.log)" -65397.9887 1e-2
check_close "Softmax k=2 d=3: BIC" "$(value_after BIC softmax.log)" 132867.5346 1e-2

# Cubic spline drift with 4 segments, order 1
"$DRIMM_BIN/DRIMM" -SpM -deg 3 -N 4 -order 1 -a "$alpha" -s "$seq" -out spm -L > spm.log 2>&1
check_close "SpM k=1 d=3 N=4: log-likelihood" "$(value_after L spm.log)" -66110.30386 1e-2

finish
