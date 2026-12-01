#!/bin/sh
# Malformed configuration (model) files: DRIMM -cf, PVALUEdmm, PROBAword and
# PROBAlength stop with an explicit error (DRIMM 2.7 read, e.g., a file with
# "//" comments without any error and computed with garbage values).
. "$(dirname "$0")/common.sh"

printf '# ab\na A\nb B\n' > ab.alpha
printf '>s\nabbaabab\n' > s.fa
cat > good.cfg <<'EOF2'
0
2
7
1
1

0
0.9 0.1
0.3 0.7
1
0.2 0.8
0.6 0.4
EOF2

# The well-formed file is accepted by the four programs
"$DRIMM_BIN/DRIMM" -cf good.cfg -a ab.alpha -out r -l s.fa > ok.log 2>&1
check "DRIMM -cf: well-formed file accepted" test $? -eq 0
"$DRIMM_BIN/PROBAword" -w ab -a ab.alpha -cf good.cfg > ok.log 2>&1
check "PROBAword: well-formed file accepted" test $? -eq 0
"$DRIMM_BIN/PROBAlength" -w 2 -a ab.alpha -s s.fa -cf good.cfg -out r > ok.log 2>&1
check "PROBAlength: well-formed file accepted" test $? -eq 0

# Malformed files
( echo "// model"; cat good.cfg ) > comment_first.cfg
sed '3s|$| // model size|' good.cfg > comment.cfg
head -n 9 good.cfg > truncated.cfg
( cat good.cfg; echo "0.5 0.5" ) > extra.cfg
sed '1s/0/9/' good.cfg > method.cfg
sed '2s/2/1/' good.cfg > alphabet.cfg
sed '4s/1/-1/' good.cfg > order.cfg

for f in comment_first comment truncated extra method alphabet order; do
  "$DRIMM_BIN/DRIMM" -cf $f.cfg -a ab.alpha -out r -l s.fa > $f.log 2>&1
  status=$?
  check "DRIMM -cf $f.cfg fails" test $status -ne 0
  check "DRIMM -cf $f.cfg: explicit error" grep -q "Error reading the configuration file $f.cfg" $f.log
done

for prog in "PVALUEdmm -w ab -c 1" "PROBAword -w ab" "PROBAlength -w 2 -s s.fa -out r"; do
  name=${prog%% *}
  $DRIMM_BIN/$prog -a ab.alpha -cf comment.cfg > p.log 2>&1
  status=$?
  check "$name with comment.cfg fails" test $status -ne 0
  check "$name with comment.cfg: explicit error" grep -q "Error reading the configuration file" p.log
done

finish
