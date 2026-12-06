#!/bin/bash
# runM.sh s BASIS seed name -> out/a2/model_<name>.txt (the recursion to 2^24)
o=out/a2/model_$4.txt; [ -s $o ] && exit 0
nice -n 19 code/model $1 $2 $3 23 > $o.tmp && mv $o.tmp $o
