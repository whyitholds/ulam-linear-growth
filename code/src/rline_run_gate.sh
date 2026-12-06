#!/bin/sh
# gate: (1) ce=24 unmodified-recursion rerun of the stored s1_p06b2 (with DUMPF on, which must not change the output) -> cmp byte-equal; (2) RED: basis dumped by DUMPB, one element (b=1000) flipped, ce=20, compared with the stored prefix
J=.; W=$J/work
S=data/growth_a2
DUMPB=$W/basis_p06b2.bin DUMPF=$W/gate_p.bin DUMPLO=4194304 DUMPHI=8388608 nice -n 19 $W/model_set 1 r:2000:0.6 2000000602 24 > $W/g_orig.txt
cmp $W/g_orig.txt $S/model_s1_p06b2.txt && echo GATE_BYTE_EQUAL
python3 -I -c "
import sys;b=bytearray(open('$W/basis_p06b2.bin','rb').read());b[999]^=1;open('$W/basis_red.bin','wb').write(bytes(b))"
nice -n 19 $W/model_set 1 f:2000:$W/basis_red.bin 0 20 > $W/g_red.txt
nice -n 19 $W/model_set 1 f:2000:$W/basis_p06b2.bin 0 20 > $W/g_f20.txt
python3 -I - <<PY
def o(f): return [l for l in open(f) if l.startswith(('oct','lam'))]
st=o('$S/model_s1_p06b2.txt'); a=o('$W/g_f20.txt'); r=o('$W/g_red.txt')
pre=[l for l in st if l.startswith('oct') and int(l.split()[1])<=18]
print('unflipped f-basis ce=20 oct lines j<=18 equal stored:', [l for l in a if l.startswith('oct')][:19]==pre)
print('RED (b=1000 flipped) differs from stored at:', [ (x.strip(),y.strip()) for x,y in zip([l for l in r if l.startswith('oct')][:19],pre) if x!=y][:2])
PY
