#!/bin/bash
# run3.sh BASIS seed name -> out/a3/<name>.txt (cap 2^28, 30 s)
o=out/a3/$3.txt; [ -s $o ] && grep -q '^world' $o && exit 0
nice -n 19 code/grow3 $1 $2 28 30 > $o.tmp && mv $o.tmp $o
