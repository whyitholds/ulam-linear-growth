#!/bin/sh
cd ./work
while ps aux | grep -q "[r]un_one.sh L8000"; do sleep 10; done
cat j8b.txt | xargs -P2 -L1 ../src/run_one.sh >> run_L8000.log 2>&1
