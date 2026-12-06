#!/bin/bash
# run3.sh L p b capexp tlimit cut  -> out/w_L<L>_p<p>_b<b>[_cut].txt + dump/...u32 ; seed = L*10^6 + round(100p)*10 + b (growA's)
L=$1; p=$2; b=$3; ce=$4; tl=$5; cut=${6:-0}
pc=$(python3 -c "print(round(100*$p))"); seed=$((L*1000000 + pc*10 + b))
tag=w_L${L}_p${p}_b${b}; [ "$cut" = 1 ] && tag=${tag}_cut
f=out/$tag.txt
[ -s "$f" ] && grep -q '^world' "$f" && exit 0
nice -n 19 code/grow3 $L $p $seed $ce $tl dump/$tag.u32 $cut > "$f.tmp" && mv "$f.tmp" "$f"
