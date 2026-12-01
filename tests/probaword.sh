#!/bin/sh
# PROBAword: probability of a word at each position under a model estimated on the
# phage lambda genome (48502 bp). A word of size 6 starts at positions 0 .. 48496,
# by default and with -pos; a position <out> beyond 48496 is refused with an
# error (DRIMM 2.7 stopped at 48494 by default and did not check -pos). The values
# agree with those of PROBAlength for the word read at the same position.
. "$(dirname "$0")/common.sh"

seq="$DRIMM_DATA/lambda.fa"
alpha="$DRIMM_DATA/dna.alpha"

"$DRIMM_BIN/DRIMM" -Poly -deg 1 -order 1 -a "$alpha" -s "$seq" -out poly > poly.log 2>&1
pw() { "$DRIMM_BIN/PROBAword" -w gttacg -a "$alpha" -cf poly.config_0.out "$@"; }

# Default range: all the positions 0 .. 48496
pw > all.log 2>&1
check "PROBAword returns 0 on success" test $? -eq 0
check "default range: 48497 positions" test "$(wc -l < gttacg.out)" -eq 48497
check "default range: first position 0" test "$(head -n 1 gttacg.out | cut -d' ' -f1)" = 0
check "default range: last position 48496" test "$(tail -n 1 gttacg.out | cut -d' ' -f1)" = 48496
# gttacg is the last word of the genome: same value as PROBAlength (tests/probalength.sh)
check_close "probability of gttacg at 48496" "$(tail -n 1 gttacg.out | cut -d' ' -f2)" 0.000134616 1e-5 relative

# -pos up to the last position: same lines as the default range
tail -n 7 gttacg.out > expected
pw -pos 48490 48496 > last.log 2>&1
check "-pos 48490 48496 returns 0" test $? -eq 0
check "-pos 48490 48496: same values as the default range" cmp -s gttacg.out expected

# -pos beyond the last position: explicit error, no output file
rm -f gttacg.out
pw -pos 48490 48497 > past.log 2>&1
check "-pos 48490 48497 fails" test $? -ne 0
check "-pos 48490 48497: message gives the last position" grep -q "at most 48496" past.log
check "-pos 48490 48497: no output file" test ! -e gttacg.out

finish
