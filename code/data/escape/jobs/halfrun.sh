#!/bin/bash
# halfrun.sh TAG L J  -> half/TAG_J<J>.txt (reached read from out/TAG.txt)
r=$(head -1 out/$1.txt | awk '{for(i=1;i<=NF;i++) if($i=="reached") print $(i+1)}')
nice -n 19 code/halfc dump/$1.u32 $2 $r $3 > half/$1_J$3.txt
