#!/bin/sh
# Exact p-values of word counts (PVALUEdmm).
# 1. Small drifting model (alphabet {a, b}, order 1, degree 1, n = 3, sequences
#    X_0..X_3): the law of the number N of occurrences of "aa" is computed by
#    enumerating the 16 sequences: P(N = 0, 1, 2, 3) = 5/12, 0.358, 0.182, 0.0433...
#    E(N) = 0.852, so N <= 0 is tested for Nobs = 0 and N >= Nobs for Nobs >= 1.
# 2. EcoRI site gaattc in the phage lambda genome (regression value of DRIMM 2.7).
. "$(dirname "$0")/common.sh"

printf '# ab\na A\nb B\n' > ab.alpha
cat > small.cfg <<'EOF'
0
2
3
1
1
0
0.9 0.1
0.3 0.7
1
0.2 0.8
0.6 0.4
EOF

pvalue() {   # last field of the result line: the p-value
  "$DRIMM_BIN/PVALUEdmm" -w "$1" -c "$2" -a "$3" -cf "$4" 2>&1 | tail -1 | awk '{print $NF}'
}
expect() {   # third field of the result line: E(N)
  "$DRIMM_BIN/PVALUEdmm" -w "$1" -c "$2" -a "$3" -cf "$4" 2>&1 | tail -1 | awk '{print $3}'
}

check_close "E(N) of aa (exact)"      "$(expect aa 0 ab.alpha small.cfg)" 0.852 1e-6
check_close "P(N <= 0) of aa (exact)" "$(pvalue aa 0 ab.alpha small.cfg)" 0.4166667 1e-5 relative
check_close "P(N >= 1) of aa (exact)" "$(pvalue aa 1 ab.alpha small.cfg)" 0.5833333 1e-5 relative
check_close "P(N >= 2) of aa (exact)" "$(pvalue aa 2 ab.alpha small.cfg)" 0.2253333 1e-5 relative
check_close "P(N >= 3) of aa (exact)" "$(pvalue aa 3 ab.alpha small.cfg)" 0.0433333 1e-5 relative

# EcoRI site in the phage lambda genome, linear model of order 1
"$DRIMM_BIN/DRIMM" -Poly -deg 1 -order 1 -a "$DRIMM_DATA/dna.alpha" -s "$DRIMM_DATA/lambda.fa" \
  -out lambda > /dev/null 2>&1
check_close "lambda: E(N) of gaattc" "$(expect gaattc 5 "$DRIMM_DATA/dna.alpha" lambda.config_0.out)" 16.1321 1e-4
check_close "lambda: P(N <= 5) of gaattc" "$(pvalue gaattc 5 "$DRIMM_DATA/dna.alpha" lambda.config_0.out)" \
  0.00124082 1e-5 relative

finish
