#!/bin/bash
# run2.sh s BASIS seed capexp tlimit name -> out/a2/<name>.txt (world + reps + fourier); the window dump is deleted
s=$1; B=$2; seed=$3; ce=$4; tl=$5; name=$6; o=out/a2/$name.txt; d=out/tmp/$name.bin
[ -s "$o" ] && grep -q '^fourier' "$o" && exit 0
nice -n 19 code/grow2 $s $B $seed $ce $tl $d > $o.tmp || exit 1
w=$(grep '^window' $o.tmp); lo=$(echo $w | awk '{print $2}'); hi=$(echo $w | awk '{print $3}')
nice -n 19 python3 code/fourier.py $d $lo $hi 11 >> $o.tmp; rm -f $d; mv $o.tmp $o
