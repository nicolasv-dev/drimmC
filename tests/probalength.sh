#!/bin/sh
# PROBAlength on the phage lambda genome (48502 bp), words of size 6.
# The words start at positions 0 .. L-w = 48496, by default and with -pos; a
# position <out> beyond L-w is refused with an error (DRIMM 2.7 stopped at 48494
# by default, read past the end of the sequence with -pos 0 48496 and returned
# the exit code 1 even on success).
. "$(dirname "$0")/common.sh"

seq="$DRIMM_DATA/lambda.fa"
alpha="$DRIMM_DATA/dna.alpha"

"$DRIMM_BIN/DRIMM" -Poly -deg 1 -order 1 -a "$alpha" -s "$seq" -out poly > poly.log 2>&1
pl() { "$DRIMM_BIN/PROBAlength" -w 6 -a "$alpha" -s "$seq" -cf poly.config_0.out "$@"; }

# Default range: all the positions 0 .. 48496
pl -out all > all.log 2>&1
check "PROBAlength returns 0 on success" test $? -eq 0
check "default range: 48497 positions" test "$(grep -vc '^>' all.probalength_6.out)" -eq 48497
check "default range: first position 0" test "$(sed -n 2p all.probalength_6.out | cut -d' ' -f1-2)" = "0 gggcgg"
check "default range: last position 48496" test "$(tail -n 1 all.probalength_6.out | cut -d' ' -f1-2)" = "48496 gttacg"
check_close "probability of gttacg at 48496 (DRIMM 2.7 model)" \
  "$(tail -n 1 all.probalength_6.out | cut -d' ' -f3)" 0.000134616 1e-5 relative

# -pos up to the last position: same lines as the default range
pl -out last -pos 48490 48496 > last.log 2>&1
check "-pos 48490 48496 returns 0" test $? -eq 0
tail -n 7 all.probalength_6.out > expected
check "-pos 48490 48496: same values as the default range" sh -c 'tail -n +2 last.probalength_6.out | cmp -s - expected'
check "-pos: no truncated word" test "$(awk 'NR > 1 && length($2) != 6' last.probalength_6.out | wc -l)" -eq 0

# -pos beyond L-w: explicit error, no output file
pl -out past -pos 48490 48497 > past.log 2>&1
check "-pos 48490 48497 fails" test $? -ne 0
check "-pos 48490 48497: message gives the last position" grep -q "at most 48496" past.log
check "-pos 48490 48497: no output file" test ! -e past.probalength_6.out

finish
