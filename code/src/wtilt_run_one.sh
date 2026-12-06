#!/bin/sh
# one job: tag L theta a seed ce [recce] -> regenerate the dose-table sequence (plant_grow, the package's call), the indicator of its set,
# the recursion from that set (model_set, to 2^recce, default ce+1), dump p(n) on (2^(ce-1), 2^ce]
tag=$1; L=$2; t=$3; a=$4; seed=$5; ce=$6; rce=${7:-$(( $6 + 1 ))}
W=./work
cd $W
[ -f seq/$tag.bin ] || PT=$t PA=$a PS=-1 nice -n 19 ./plant_grow world $L 0.5 $seed $ce 3000 $(( 1 << $ce )) seq/$tag.bin > seq/$tag.txt
python3 -I - seq/$tag.bin rec/$tag.basis $L <<'PY'
import sys, numpy as np
L=int(sys.argv[3]); m=np.fromfile(sys.argv[1],dtype=np.uint32).astype(np.int64); b=np.zeros(L,np.uint8); b[m[m<=L]-1]=1; open(sys.argv[2],'wb').write(b.tobytes())
PY
DUMPF=rec/$tag.p DUMPLO=$(( 1 << ($ce-1) )) DUMPHI=$(( 1 << $ce )) nice -n 19 ./model_set 1 f:$L:rec/$tag.basis 0 $rce > rec/$tag.txt
echo done $tag
