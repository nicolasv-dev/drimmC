#!/bin/sh
# Model size: a sequence X_0 .. X_n has n + 1 letters and a model of size n
# (DRIMM 2.8.1). Giving -n n explicitly must give the same model as the default,
# and a simulation under a model of size n has n + 1 letters, whatever the order.
. "$(dirname "$0")/common.sh"

seq="$DRIMM_DATA/lambda.fa"
alpha="$DRIMM_DATA/dna.alpha"
n=48501   # lambda: 48502 letters

for m in Poly PolyM Softmax; do
  for k in 0 1; do
    "$DRIMM_BIN/DRIMM" -$m -deg 2 -order $k -a "$alpha" -s "$seq" -out d > /dev/null 2>&1
    "$DRIMM_BIN/DRIMM" -$m -deg 2 -order $k -a "$alpha" -s "$seq" -n $n -out g > /dev/null 2>&1
    check "$m k=$k: model size n = L - 1 written in the model file" \
      test "$(sed -n 3p d.config_0.out)" = $n
    check "$m k=$k: -n $n gives the same model as the default" \
      cmp -s d.config_0.out g.config_0.out
  done
done

# Simulations: n + 1 letters (X_0 .. X_n)
letters() { grep -v '^>' "$1" | tr -d ' \n\r' | wc -c | tr -d ' '; }
for k in 0 1 2; do
  "$DRIMM_BIN/DRIMM" -Poly -deg 1 -order $k -a "$alpha" -s "$seq" -simu 1 -out s > /dev/null 2>&1
  check "simulation k=$k: $((n + 1)) letters" test "$(letters s.simulation_0.out)" -eq $((n + 1))
  "$DRIMM_BIN/DRIMM" -Poly -deg 1 -order $k -a "$alpha" -s "$seq" -n 99 -simu 1 -out t > /dev/null 2>&1
  check "simulation k=$k with -n 99: 100 letters" test "$(letters t.simulation_0.out)" -eq 100
done

finish
