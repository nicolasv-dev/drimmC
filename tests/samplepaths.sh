#!/bin/sh
# Several sequences of different lengths with -sm and -ss (DRIMM 2.8.4), as fit_dmm() of
# drimmR. A sequence X_0 .. X_m is (the beginning of) a sample path of a chain of size
# n_h >= m: its transitions are at the positions t/n_h, for the estimation and for -L,
# -AIC and -BIC.
#   -sm: by default n_h = m (relative positions), as fit.method = "mean";
#   -ss: by default n_h = n = max m (absolute positions, the shorter sequences are
#        truncated chains of size n), as fit.method = "sum";
#   -n <model_size_file>: n_h given for each sequence, as model.size = c(n_1, n_2).
# DRIMM 2.8.3 computed L, AIC and BIC at the positions t/n of the model with -sm, and
# estimated -ss with n_h = m (but L at t/n); -n <model_size_file> was refused with -ss.
# Reference values: drimmR 1.2.0.9002, fit_dmm(degree = 2), logLik(), AIC() and BIC() of
# each sequence. -Poly corrects the negative probabilities as drimmR (on the support).
# Sequences: letters 1-3000 and 3001-4500 of the phage lambda genome.
. "$(dirname "$0")/common.sh"

alpha="$DRIMM_DATA/dna.alpha"
grep -v '^>' "$DRIMM_DATA/lambda.fa" | tr -d ' \n\r' > lam.txt
{ echo ">first"; cut -c1-3000 lam.txt; echo ">second"; cut -c3001-4500 lam.txt; } > two.fa
printf '2999\n1499\n' > own.sizes     # n_h = m
printf '3100\n1600\n' > given.sizes
printf '2999\n1000\n' > small.sizes   # 1000 < m = 1499: error

drimm() { "$DRIMM_BIN/DRIMM" -Poly -deg 2 -a "$alpha" "$@"; }
# val NAME LABEL FILE: number following "NAME : LABEL =" in FILE
val() { sed -n "s/^$1 : $2 *= *\([-0-9.eE+]*\).*/\1/p" "$3" | head -1; }
ref() {  # ref TEXT LABEL NAME EXPECTED FILE
  check_close "$1: $2 of the sequence $3 (drimmR)" "$(val "$3" "$2" "$5")" "$4" 1e-6 relative
}

for k in 1 2; do
  # -sm: default = -n <lengths - 1>
  drimm -order $k -sm two.fa -out md -L -AIC -BIC -l two.fa > md$k.log 2>&1
  drimm -order $k -sm two.fa -n own.sizes -out mo -L > mo$k.log 2>&1
  drimm -order $k -sm two.fa -n given.sizes -out mg -L -l two.fa > mg$k.log 2>&1
  check "-sm k=$k: default = -n <lengths - 1> (relative positions)" \
    cmp -s md.config_sm.out mo.config_sm.out
  check "-sm k=$k: same L with -n <lengths - 1>" \
    test "$(val second L md$k.log)" = "$(val second L mo$k.log)"
  check "-sm k=$k: -l on the same sequences gives -L" \
    test "$(val second l md$k.log)" = "$(val second L md$k.log)"
  check "-sm k=$k: -l not available with -n <model_size_file>" \
    grep -q "No l : model sizes given by a file" mg$k.log
  # -ss: default = -n <longest length - 1>
  drimm -order $k -ss two.fa -out sd -L -AIC -BIC -l two.fa > sd$k.log 2>&1
  drimm -order $k -ss two.fa -n 2999 -out sn -L > sn$k.log 2>&1
  drimm -order $k -ss two.fa -n given.sizes -out sg -L -l two.fa > sg$k.log 2>&1
  drimm -order $k -ss two.fa -n own.sizes -out so -L > so$k.log 2>&1
  check "-ss k=$k: default = -n <longest length - 1> (absolute positions)" \
    cmp -s sd.config_ss.out sn.config_ss.out
  check "-ss k=$k: -l on the same sequences gives -L" \
    test "$(val second l sd$k.log)" = "$(val second L sd$k.log)"
  check "-ss k=$k: -l not available with -n <model_size_file>" \
    grep -q "No l : model sizes given by a file" sg$k.log
done

# Values of drimmR
ref "-sm k=1"           L   first  -4087.52101376 md1.log
ref "-sm k=1"           L   second -2030.19125554 md1.log
ref "-sm k=1"           AIC second  4132.38251108 md1.log
ref "-sm k=1"           BIC second  4323.65844502 md1.log
ref "-sm k=1 sizes"     L   first  -4088.54038750 mg1.log
ref "-sm k=1 sizes"     L   second -2030.13858998 mg1.log
ref "-sm k=2"           L   first  -3979.27477053 md2.log
ref "-sm k=2"           L   second -1958.88877251 md2.log
ref "-sm k=2"           AIC second  4205.77754501 md2.log
ref "-sm k=2"           BIC second  4970.88128076 md2.log
ref "-sm k=2 sizes"     L   first  -3983.62178067 mg2.log
ref "-sm k=2 sizes"     L   second -1958.36268629 mg2.log
ref "-ss k=1"           L   first  -4076.29421239 sd1.log
ref "-ss k=1"           L   second -2037.80235974 sd1.log
ref "-ss k=1"           AIC second  4147.60471947 sd1.log
ref "-ss k=1"           BIC second  4338.88065341 sd1.log
ref "-ss k=1 sizes"     L   first  -4076.26174612 sg1.log
ref "-ss k=1 sizes"     L   second -2038.06892314 sg1.log
ref "-ss k=1 relative"  L   first  -4076.44402520 so1.log
ref "-ss k=1 relative"  L   second -2037.69019472 so1.log
ref "-ss k=2"           L   first  -3943.20812507 sd2.log
ref "-ss k=2"           L   second -1987.18080471 sd2.log
ref "-ss k=2"           AIC second  4262.36160941 sd2.log
ref "-ss k=2"           BIC second  5027.46534515 sd2.log
ref "-ss k=2 sizes"     L   first  -3946.76453267 sg2.log
ref "-ss k=2 sizes"     L   second -1979.76794539 sg2.log
ref "-ss k=2 relative"  L   first  -3947.60853581 so2.log
ref "-ss k=2 relative"  L   second -1978.51922284 so2.log

# A model size smaller than the length of its sequence - 1 is an error
for o in -sm -ss; do
  drimm -order 1 $o two.fa -n small.sizes -out e -L > e.log 2>&1
  check "$o: model size < length - 1 is an error (exit code 1)" test $? -eq 1
  check "$o: the error names the sequence" grep -q "sequence second is 1000" e.log
done

finish
