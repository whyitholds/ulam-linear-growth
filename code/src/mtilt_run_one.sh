#!/bin/sh
# usage: run_one.sh L a sign th ce  -> out/L<L>_a<a>_<sign>_t<th>_e<ce>.txt
cd "$(dirname "$0")/.." || exit 1
nice -n 19 code/model_tilt $1 0.5 $2 $4 $3 $5 > out/L$1_a$2_$3_t$4_e$5.txt.tmp && mv out/L$1_a$2_$3_t$4_e$5.txt.tmp out/L$1_a$2_$3_t$4_e$5.txt
