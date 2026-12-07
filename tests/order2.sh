#!/bin/sh
# Models of order k = 2 (DRIMM 2.8.2). The first k letters X_0..X_{k-1} follow the
# stationary law of Pi_{(k-1)/n} (as in the log-likelihood and in drimmR), then X_t
# follows Pi_t given the k previous letters.
# 1. Small drifting model (alphabet {a, b}, order 2, degree 1, n = 4, sequences
#    X_0..X_4): the law of the number N of occurrences of "aba" and the laws of the
#    X_t are computed by enumerating the 32 sequences:
#    P(N = 0, 1, 2) = 0.6362299, 0.3348046, 0.0289655, E(N) = 0.3927356;
#    P(X_t = a) = 0.482759, 0.482759, 0.427586, 0.388793, 0.369241 (t = 0..4);
#    P(aba at s) = 0.0804598, 0.135172, 0.177103 (s = 0..2; their sum is E(N));
#    P(ab at s) = 0.1341, 0.193103, 0.221379, 0.235638 (word shorter than the order);
#    P(bab at 1) = 0.062069 (PROBAlength on the sequence ababa). DRIMM 2.8.3.
# 2. Simulation of an order-2 model of the phage lambda genome (10^6 letters): the
#    model re-estimated on the simulated sequence is close to the simulating model
#    (DRIMM 2.8.1 kept only the last letter as context).
. "$(dirname "$0")/common.sh"

printf '# ab\na A\nb B\n' > ab.alpha
cat > o2.cfg <<'EOF2'
0
2
4
2
1
0
0.9 0.1
0.4 0.6
0.7 0.3
0.2 0.8
1
0.3 0.7
0.8 0.2
0.5 0.5
0.1 0.9
EOF2

pv() { "$DRIMM_BIN/PVALUEdmm" -w aba -c "$1" -a ab.alpha -cf o2.cfg 2>&1 | tail -1 | awk -v f="$2" '{print $f}'; }
check_close "order 2: E(N) of aba (exact)"      "$(pv 0 3)" 0.3927356 1e-5 relative
check_close "order 2: P(N <= 0) of aba (exact)" "$(pv 0 5)" 0.6362299 1e-5 relative
check_close "order 2: P(N >= 1) of aba (exact)" "$(pv 1 5)" 0.3637701 1e-5 relative
check_close "order 2: P(N >= 2) of aba (exact)" "$(pv 2 5)" 0.0289655 1e-5 relative

"$DRIMM_BIN/DRIMM" -cf o2.cfg -a ab.alpha -out d -dist > /dev/null 2>&1
t=0
for e in 0.482759 0.482759 0.427586 0.388793 0.369241; do
  check_close "order 2: P(X_$t = a) (exact)" "$(awk -v t=$t '$1 == t {print $2}' d.trace_dist_*.out)" $e 1e-5
  t=$((t + 1))
done

# Exact word probabilities (PROBAword, PROBAlength; DRIMM 2.8.3)
"$DRIMM_BIN/PROBAword" -w aba -a ab.alpha -cf o2.cfg > /dev/null 2>&1
s=0
for e in 0.0804598 0.135172 0.177103; do
  check_close "order 2: P(aba at $s) (exact)" "$(awk -v s=$s '$1 == s {print $2}' aba.out)" $e 1e-5 relative
  s=$((s + 1))
done
"$DRIMM_BIN/PROBAword" -w ab -a ab.alpha -cf o2.cfg > /dev/null 2>&1
s=0
for e in 0.1341 0.193103 0.221379 0.235638; do
  check_close "order 2: P(ab at $s) (exact)" "$(awk -v s=$s '$1 == s {print $2}' ab.out)" $e 1e-5 relative
  s=$((s + 1))
done
printf '>s\nababa\n' > s.fa
"$DRIMM_BIN/PROBAlength" -w 3 -s s.fa -a ab.alpha -cf o2.cfg -out pl > /dev/null 2>&1
check_close "order 2: PROBAlength, P(bab at 1) (exact)" "$(awk '$1 == 1 {print $3}' pl.probalength_3.out)" 0.062069 1e-5 relative

# Simulation and re-estimation (homogeneous model of order 2, degree 0)
"$DRIMM_BIN/DRIMM" -Poly -deg 0 -order 2 -a "$DRIMM_DATA/dna.alpha" -s "$DRIMM_DATA/lambda.fa" -out m > /dev/null 2>&1
sed '3s/.*/999999/' m.config_0.out > big.cfg
"$DRIMM_BIN/DRIMM" -cf big.cfg -a "$DRIMM_DATA/dna.alpha" -out sim -simu 1 > /dev/null 2>&1
"$DRIMM_BIN/DRIMM" -Poly -deg 0 -order 2 -a "$DRIMM_DATA/dna.alpha" -s sim.simulation.out -out back > /dev/null 2>&1
d=$(awk 'FNR > 6 && NF == 4 { if (FNR == NR) a[FNR] = $0; else { split(a[FNR], x); for (j = 1; j <= 4; j++) { e = x[j] - $j; if (e < 0) e = -e; if (e > m) m = e } } }
         END { print m + 0 }' m.config_0.out back.config_0.out)
check_close "order 2: simulated sequence gives back the model (max difference)" "$d" 0 0.015

finish
