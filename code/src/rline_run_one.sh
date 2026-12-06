#!/bin/sh
# one set: the stored recursion's own call (model_set = model + 3 dump lines), to 2^25, p(n) dumped on (2^22, 2^24] as float64
J=.; W=$J/work
n=$1; b=$2; seed=$3; [ -s $W/$n.txt ] && exit 0
DUMPF=$W/$n.p DUMPLO=4194304 DUMPHI=16777216 nice -n 19 $W/model_set 1 $b $seed 25 > $W/$n.txt.tmp && mv $W/$n.txt.tmp $W/$n.txt; echo done $n
