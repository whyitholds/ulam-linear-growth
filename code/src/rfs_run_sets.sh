#!/bin/sh
# one job: tag t a s seed -> regenerate the set's sequence (plant_grow), the indicator of its set, the recursion from that set (model_set, ce=23), dump p(n) on (2^21,2^22]
tag=$1; t=$2; a=$3; s=$4; seed=$5
J=.; W=$J/work; ST=data/plant/noteplant
mkdir -p $W/seq $W/rec
PT=$t PA=$a PS=$s nice -n 19 $W/plant_grow world 2000 0.5 $seed 22 600 4194304 $W/seq/$tag.bin > $W/seq/$tag.txt
python3 -I - $W/seq/$tag.bin $W/rec/$tag.basis <<'PY'
import sys, numpy as np
m=np.fromfile(sys.argv[1],dtype=np.uint32).astype(np.int64); b=np.zeros(2000,np.uint8); b[m[m<=2000]-1]=1; open(sys.argv[2],'wb').write(b.tobytes())
PY
DUMPF=$W/rec/$tag.p DUMPLO=2097152 DUMPHI=4194304 nice -n 19 $W/model_set 1 f:2000:$W/rec/$tag.basis 0 23 > $W/rec/$tag.txt
echo done $tag
