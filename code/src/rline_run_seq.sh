#!/bin/sh
# regenerate the sequence of a Table-3 set with the stored program (grow2, unchanged) to 2^25 and dump the window (2^23,2^24]'s late members
J=.; W=$J/work
n=$1; b=$2; seed=$3; [ -s $W/seq/$n.txt ] && exit 0
nice -n 19 $W/grow2 1 $b $seed 25 300 $W/seq/$n.bin > $W/seq/$n.txt.tmp && mv $W/seq/$n.txt.tmp $W/seq/$n.txt; echo done $n
