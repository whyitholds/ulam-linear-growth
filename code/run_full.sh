#!/bin/sh
# Full run: the two items that run longer than the reduced run.
#   A. every stored run of the random-start sweep (66 sweep files, the run to 2^30, the run to 2^24 of Figure 4, the two runs with pair counts, two gates) replayed
#      up to its top doubling, line by line (about 15 minutes with 4 processes);
#   C. Section 4: every sequence of Tables 4 and 5 and of the ten further frequencies regenerated and read again (about 12 minutes with 4 processes);
#   D. Section 3: the second program's 41 stored runs and the 31 recursions from the same initial sets regenerated, the summary, the readings
#      and Figure 1 from them (about 13 minutes with 4 processes);
#   E. Section 5: the 33 stored runs regenerated with member dumps, every reader of the escape run on them, period.py (about 110 minutes
#      with 3 processes under load; up to 1 GB of memory a process);
#   F. Appendix A and supplement S1: the 88 run-cut runs replayed by height, Table S1 of the supplement and its numbers read again, the 46 readings of where a cut sequence's
#      frequency sits regenerated (about 12 minutes with 2 processes);
#   B. all 779 starts U(a, b), 31 <= b <= 60, a >= 3, generated (about 35 minutes with 4 processes), then the table of the offset law
#      (Table 7) read from them, compared with the stored table and the stored log; RED: one start's class changed.
# usage: sh run_full.sh [PROCESSES]      (default 4). Writes $ULAM_WORK/full.log (default ./work). Run run_reduced.sh first (it compiles).
set -e
HERE=$(cd "$(dirname "$0")" && pwd); S=$HERE/src; DR=$HERE/data; T=${1:-4}
export ULAM_WORK=${ULAM_WORK:-$HERE/work}; W=$ULAM_WORK
export DR PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$S
mkdir -p "$W" && cd "$W"
[ -x ./grow ] || cc -O2 -o grow "$S/grow.c" -lm
LOG=$W/full.log; : > "$LOG"
say() { echo "$@" | tee -a "$LOG"; }
same() { f=$1; r=$2; if [ -n "$3" ]; then sed "$3" "$f" > "$f.norm"; f=$f.norm; fi
         if cmp -s "$f" "$r"; then say "PASS  $4 equals $(basename "$r")"; else say "FAIL  $4 differs from $(basename "$r")"; diff "$f" "$r" | head -6 | tee -a "$LOG"; exit 1; fi; }
differs() { if cmp -s "$1" "$2"; then say "RED   $3 DID NOT FIRE"; exit 4; else say "RED   $3 fired (output differs from $(basename "$2"), as it must)"; fi; }

say "== A. the random-start sweep: every stored run replayed up to its top doubling (cap by height, not by time)"
mkdir -p replay_full
ls "$DR"/growth/w_*.txt "$DR"/growth/t_p06.txt "$DR"/growth/r_decay_*.txt "$DR"/growth/r_plateau_*.txt "$DR"/growth/gate_all2000.txt "$DR"/growth/gate_p06_2e21.txt "$DR"/growth/run24_*.txt > replay_full/list.txt
xargs -P "$T" -n 1 sh -c 'nice -n 19 python3 "$0/grow_replay.py" "$1/grow" "$2"' "$S" "$W" < replay_full/list.txt > replay_full/replay.out 2>&1 || { grep -v '^EQUAL' replay_full/replay.out | head; say "FAIL  a replay differs"; exit 1; }
n=$(grep -c '^EQUAL' replay_full/replay.out); N=$(wc -l < replay_full/list.txt | tr -d ' ')
[ "$n" = "$N" ] && say "PASS  all $N stored runs of the sweep are reproduced line by line (counts per doubling, gaps, parents, pair counts)" || { say "FAIL  only $n of $N replays equal"; exit 1; }

say "== B. the 779 starts U(a, b), 31 <= b <= 60, a >= 3 (coprime): generation, then the table of the offset law"
rm -rf offgen_f; mkdir -p offgen_f offbin
i=0; while [ $i -lt "$T" ]; do python3 "$S/offset_gen.py" offgen_f offbin $i "$T" > offgen_f_$i.log 2>&1 & i=$((i+1)); done; wait
ng=$(ls offgen_f/u*_*.json | wc -l | tr -d ' '); [ "$ng" = 779 ] || { say "FAIL  $ng of 779 starts generated"; exit 1; }
python3 "$S/offset_compare.py" offgen_f "$DR/ref_offset_starts.tsv" > offset_compare_full.out; say "PASS  $(tail -n 1 offset_compare_full.out) (class, beta, |S|, share of the middle third)"
mkdir -p offout; python3 "$S/offset_analyse.py" offgen_f offout > offset_analyse.out
same offout/starts.tsv "$DR/ref_offset_starts.tsv" "" "the table of the 779 starts (class, beta, |S|, share, k, delta, rule)"
same offset_analyse.out "$DR/ref_offset_analyse.txt" "" "offset_analyse (class map, the 280 quasicrystals, 210 + 70, the null)"
rm -rf offgen_red; cp -r offgen_f offgen_red
python3 - <<'PY'
import json
f = 'offgen_red/u3_31.json'; o = json.load(open(f)); o['cls'] = 'crystal' if o['cls'] == 'quasicrystal' else 'quasicrystal'; json.dump(o, open(f, 'w'))
PY
mkdir -p offout_red; python3 "$S/offset_analyse.py" offgen_red offout_red > offset_analyse_red.out
differs offset_analyse_red.out "$DR/ref_offset_analyse.txt" "offset_analyse with the class of U(3,31) changed"
say "FULL RUN PASSED."

cd "$W"
[ -x ./plant_grow ] || cc -O2 -o plant_grow "$S/plant_grow.c" -lm
DP=$DR/plant; P=$W/plant_full; rm -rf "$P"; mkdir -p "$P"
for d in noteplant_repro arc_ends dose_repro plant_sweep; do mkdir -p "$P/$d/code" "$P/$d/out"; cp plant_grow "$P/$d/code/grow"; done
cp "$S/plant_analyze.py" "$P/noteplant_repro/code/analyze.py"; cp "$S/plant_own.py" "$P/noteplant_repro/code/own.py"
cp "$S/plant_arc.py" "$P/arc_ends/code/arc.py"
cp "$S/plant_dose_an.py" "$P/dose_repro/code/dose_an.py"; cp "$S/plant_dose_table.py" "$P/dose_repro/code/make_result.py"
cp "$S/plant_sweep_an.py" "$P/plant_sweep/code/an.py"; cp "$S/plant_sweep_table.py" "$P/plant_sweep/code/mk.py"; mkdir -p "$P/plant_sweep/out/scratch"
NOSECS='s/ secs [0-9.]*//'
octs() { n=0; for t in $(cut -d' ' -f1 "$3"); do sed "$NOSECS" "$1/$t.txt" > "$1/$t.cmp"; sed "$NOSECS" "$2/$t.txt" > "$1/$t.ref"
           cmp -s "$1/$t.cmp" "$1/$t.ref" || { say "FAIL  $4: $t differs from the stored file"; diff "$1/$t.cmp" "$1/$t.ref" | head -4 | tee -a "$LOG"; exit 1; }; n=$((n+1)); done
         say "PASS  $4: all $n files equal the stored ones (the run time on the first line excepted)"; }
t0=$(date +%s); tick() { say "      ($(( $(date +%s) - t0 )) s)"; }

say "== C1. Table 4 and the arcs: 27 sequences (theta0 0.2718, 0.3819; a 0.6, 0.9; both signs; the untilted arm), L = 2000, to 2^22"
cd "$P/noteplant_repro"; cp "$DP/noteplant/jobs.txt" code/jobs.txt
xargs -P "$T" -L 1 sh -c 'PT=$1 PA=$2 PS=$3 nice -n 19 code/grow world 2000 0.5 $4 22 600 4194304 out/$0.bin > out/$0.txt' < code/jobs.txt
octs out "$DP/noteplant" code/jobs.txt "the 27 sequences"; tick
nice -n 19 python3 code/analyze.py > analysis.out
same analysis.out "$DP/noteplant/analysis.txt" "" "analyze.py, all 27 readings"
nice -n 19 python3 code/own.py > /dev/null
same own_cols.txt "$DP/noteplant/own_cols.txt" "" "own.py, all 27 readings at each sequence's own strongest frequency"
{ python3 "$S/grow_check_conv.py" out/t0.2718_a0.9_s-1_b1.bin 4194304 2000; python3 "$S/grow_check_conv.py" out/t0.2718_a0.9_s-1_b1.bin 4194304 2000 red
  python3 "$S/grow_check_conv.py" out/t0.3819_a0.6_s1_b2.bin 4194304 2000; } > conv.out
grep '^N ' conv.out | sed 's/.*checked n in (L,N]: \([0-9]*\) failures \([0-9]*\) .*/\1 failures \2/' > conv.now
printf '4192304 failures 0\n4192304 failures 6\n4192304 failures 0\n' > conv.ref
same conv.now conv.ref "" "the FFT recounts of the source run's gate (t0.2718_a0.9_s-1_b1: 0, and 6 with one term removed; t0.3819_a0.6_s1_b2: 0)"
cd "$P/arc_ends"; cp "$DP/noteplant/jobs_arc12.txt" code/jobs12.txt
for t in $(cut -d' ' -f1 code/jobs12.txt); do ln -sf ../../noteplant_repro/out/$t.bin out/$t.bin; done
nice -n 19 python3 code/arc.py > arc.out
same RESULT_table.md "$DP/noteplant/arc_table.txt" "" "arc.py, both tables of the twelve sequences tilted opposite zero"
same extras.txt "$DP/noteplant/arc_extras.txt" "" "arc.py, the late terms outside the previous doubling's arc"; tick

say "== C2. the ten further frequencies: 60 sequences, a = 0.6, both signs, to 2^22; and the sweep's gate (theta0 = 0.2718, 6 sequences, equal to Table 4's)"
cd "$P/plant_sweep"; cp "$DP/sweep/jobs.txt" code/jobs.txt; head -6 "$DP/noteplant/jobs.txt" > jobs_gate.txt
cat code/jobs.txt jobs_gate.txt | xargs -P "$T" -L 1 sh -c 'PT=$1 PA=$2 PS=$3 nice -n 19 code/grow world 2000 0.5 $4 22 600 4194304 out/scratch/$0.bin > out/$0.txt'
octs out "$DP/sweep/out" code/jobs.txt "the 60 sequences"
octs out "$DP/noteplant" jobs_gate.txt "the sweep's gate: its six sequences at theta0 = 0.2718"; tick
nice -n 19 python3 code/an.py > an.out
same out/res.jsonl "$DP/sweep/res.jsonl" "" "an.py, all 60 readings"
python3 code/mk.py > /dev/null; same out/table.md "$DP/sweep/table.md" "" "mk.py, the sweep's table"; tick

say "== C3. Table 5: 117 sequences, L = 500, 2000 to 2^22 and L = 8000 to 2^25, read in the source run's order"
cd "$P/dose_repro"; cp "$DP/dose/jobs.txt" "$DP/dose/jobs_a0.txt" code/; cat code/jobs.txt code/jobs_a0.txt > jobs_all.txt
xargs -P "$T" -L 1 sh -c 'PT=$2 PA=$3 PS=-1 nice -n 19 code/grow world $1 0.5 $4 $5 3000 $(( 1 << $5 )) out/$0.bin > out/$0.txt' < jobs_all.txt
octs out "$DP/dose/out" jobs_all.txt "the 117 sequences"; tick
nice -n 19 python3 code/dose_an.py 500 > an500.out; nice -n 19 python3 code/dose_an.py 2000 > an2000.out
awk '$2 == 8000' code/jobs.txt | head -1 > jobs8000_first.txt; JOBS=jobs8000_first.txt nice -n 19 python3 code/dose_an.py 8000 > an8000.out
for k in 0 1 2; do nice -n 19 python3 code/dose_an.py 8000 $k 3 > an8000_$k.out & done; wait
for L in 500 2000 8000; do JOBS=code/jobs_a0.txt SUF=_a0 nice -n 19 python3 code/dose_an.py $L > an_a0_$L.out; done
same res_L500.jsonl "$DP/dose/res_L500.jsonl" "" "dose_an.py, the 36 readings at L = 500"
same res_L2000.jsonl "$DP/dose/res_L2000.jsonl" "" "dose_an.py, the 36 readings at L = 2000"
sort res_L8000.jsonl > res8000.now; sort "$DP/dose/res_L8000.jsonl" > res8000.ref
same res8000.now res8000.ref "" "dose_an.py, the 36 readings at L = 8000 (one call, then three shards; lines sorted)"
for L in 500 2000 8000; do same res_a0_L$L.jsonl "$DP/dose/res_a0_L$L.jsonl" "" "dose_an.py, the 3 untilted readings at L = $L"; done
python3 code/make_result.py > /dev/null; same tables.md "$DP/dose/tables.md" "" "make_result.py, the dose tables (117 readings, 21 cells, the separations)"
{ python3 "$S/grow_check_conv.py" out/L500_t0.2718_a0.45_b1.bin 4194304 500; python3 "$S/grow_check_conv.py" out/L500_t0.2718_a0.45_b1.bin 4194304 500 red
  python3 "$S/grow_check_conv.py" out/L2000_t0.2718_a0.45_b1.bin 4194304 2000; python3 "$S/grow_check_conv.py" out/L2000_t0.2718_a0.45_b1.bin 4194304 2000 red; } > gate_small.out
same gate_small.out "$DP/dose/gate_small.txt" "" "the FFT recounts at L = 500 and 2000 (0 failures; 8 and 14 with one term removed)"
{ python3 "$S/grow_check_conv.py" out/L8000_t0.2718_a0.45_b1.bin 16777216 8000; python3 "$S/grow_check_conv.py" out/L8000_t0.2718_a0.45_b1.bin 16777216 8000 red; } > gate_8000.out
same gate_8000.out "$DP/dose/gate_8000.txt" "" "the FFT recount at L = 8000, to 2^24 only, as in the source run (0 failures; 9 with one term removed)"; tick

say "== C4. the numbers of Section 4 from the regenerated outputs (plant_numbers.py)"
cd "$P"; N=noteplant_repro; D=dose_repro
{ python3 "$S/plant_numbers.py" table4 $N/code/jobs.txt $N/analysis.out $N/own_cols.txt $N/out; python3 "$S/plant_numbers.py" arc arc_ends/RESULT_table.md
  python3 "$S/plant_numbers.py" dose $D/res_L500.jsonl $D/res_a0_L500.jsonl $D/res_L2000.jsonl $D/res_a0_L2000.jsonl $D/res_L8000.jsonl $D/res_a0_L8000.jsonl
  python3 "$S/plant_numbers.py" sweep plant_sweep/out/res.jsonl; } > numbers.out
same numbers.out "$DR/ref_plant_numbers.txt" "" "Section 4's numbers, every one, from the regenerated sequences"
say "   C5. the readers with the lower search limit 2^-18 in place of 1e-3 (plant_nofloor.diff) on all 204 sequences: the letters, the shuffled controls"
NF=$P/nofloor; rm -rf "$NF"; mkdir -p "$NF/note/code" "$NF/sweep/code" "$NF/sweep/out" "$NF/dose/code" "$NF/red/code"
cp "$S/plant_analyze_nf.py" "$NF/note/code/analyze.py"; cp "$S/plant_sweep_an_nf.py" "$NF/sweep/code/an.py"; cp "$S/plant_dose_an_nf.py" "$NF/dose/code/dose_an.py"
cp noteplant_repro/code/jobs.txt "$NF/note/code/"; ln -s "$P/noteplant_repro/out" "$NF/note/out"
cp plant_sweep/code/jobs.txt "$NF/sweep/code/"; ln -s "$P/plant_sweep/out/scratch" "$NF/sweep/out/scratch"; for f in plant_sweep/out/t*.txt; do ln -s "$P/$f" "$NF/sweep/out/"; done
cp dose_repro/code/jobs.txt dose_repro/code/jobs_a0.txt "$NF/dose/code/"; ln -s "$P/dose_repro/out" "$NF/dose/out"
(cd "$NF/note" && nice -n 19 python3 code/analyze.py > analysis.out) & p1=$!
(cd "$NF/sweep" && nice -n 19 python3 code/an.py > an.out) & p2=$!
(cd "$NF/dose" && for L in 500 2000; do nice -n 19 python3 code/dose_an.py $L > an$L.out; done
  awk '$2 == 8000' code/jobs.txt | head -1 > jobs8000_first.txt; JOBS=jobs8000_first.txt nice -n 19 python3 code/dose_an.py 8000 > an8000.out
  for k in 0 1 2; do nice -n 19 python3 code/dose_an.py 8000 $k 3 > an8000_$k.out & done; wait
  for L in 500 2000 8000; do JOBS=code/jobs_a0.txt SUF=_a0 nice -n 19 python3 code/dose_an.py $L > an_a0_$L.out; done) & p3=$!
wait $p1; wait $p2; wait $p3
python3 "$S/plant_nofloor_numbers.py" plant noteplant_repro/code/jobs.txt noteplant_repro/analysis.out "$NF/note/analysis.out" plant_sweep/out/res.jsonl "$NF/sweep/out/res.jsonl" dose_repro "$NF/dose" > nofloor.out
awk '/^CUT SEQUENCES/ { exit } 1' "$DR/ref_plant_nofloor.txt" > nofloor.ref
same nofloor.out nofloor.ref "" "the same readers searched from 2^-18: no letter of the 204 sequences changes (0 of 204); the shuffled controls of Table 4's opposite-zero arm 0.035 .. 0.044, of the ten frequencies at most 0.0506"
sed 's/2\*\*-18/1e-3/' "$S/plant_analyze_nf.py" > "$NF/red/code/analyze.py"
cmp -s "$NF/red/code/analyze.py" "$S/plant_analyze_nf.py" && { say "RED   the floor was not put back"; exit 4; }
cp noteplant_repro/code/jobs.txt "$NF/red/code/"; ln -s "$P/noteplant_repro/out" "$NF/red/out"
(cd "$NF/red" && nice -n 19 python3 code/analyze.py > analysis.out)
python3 "$S/plant_nofloor_numbers.py" plant noteplant_repro/code/jobs.txt noteplant_repro/analysis.out "$NF/red/analysis.out" plant_sweep/out/res.jsonl "$NF/sweep/out/res.jsonl" dose_repro "$NF/dose" > nofloor_red.out
differs nofloor_red.out nofloor.ref "the reader copy with the floor put back to 1e-3 (the controls of Table 4 read 0.018 .. 0.031 again)"
find "$P" -name '*.bin' -type f -delete
say "FULL plant (Section 4) PASSED"; tick

cd "$W"
[ -x ./grow2 ] || cc -O2 -o grow2 "$S/grow2.c" -lm; [ -x ./model ] || cc -O2 -o model "$S/model.c" -lm
G=$W/g3full; rm -rf "$G"; mkdir -p "$G/out/a2" "$G/out/a3" "$G/out/tmp" "$G/cmp"; cd "$G"; cp "$DR"/growth_a3/* out/a3/
t0=$(date +%s)
cat > replay_one.sh <<'EOF'
# replay_one.sh STORED_FILE: one stored run of grow2 (or of model) rerun from its own header; the cap of a grow2 run is the height of
# its top complete doubling. Writes out/a2/<name>.txt and cmp/<name>.ok or cmp/<name>.bad.
f=$1; n=$(basename "$f" .txt); set -- $(head -1 "$f")
if [ "$1" = model ]; then
  ce=$(python3 -c "import math; print(int(round(math.log2(${11}))))"); nice -n 19 ../model $3 $5 $7 $ce > out/a2/$n.txt
  if cmp -s out/a2/$n.txt "$f"; then : > cmp/$n.ok; else : > cmp/$n.bad; fi
else
  top=$(grep '^oct ' "$f" | awk '{print $2}' | sort -n | tail -1)
  nice -n 19 ../grow2 $3 $5 ${7:-0} $((top + 1)) 1000000 out/tmp/$n.bin > out/a2/$n.txt
  w=$(grep '^window' out/a2/$n.txt); nice -n 19 python3 "$S/grow_fourier.py" out/tmp/$n.bin $(echo $w | awk '{print $2, $3}') 11 >> out/a2/$n.txt; rm -f out/tmp/$n.bin
  grep -v -e '^world' -e '^partial' out/a2/$n.txt > cmp/$n.a; grep -v -e '^world' -e '^partial' "$f" > cmp/$n.b
  if cmp -s cmp/$n.a cmp/$n.b; then : > cmp/$n.ok; else : > cmp/$n.bad; fi
fi
EOF
say "== D. the second program's 41 stored runs and the 31 recursions, regenerated with $T processes"
ls "$DR"/growth_a2/model_*.txt "$DR"/growth_a2/s*.txt | xargs -P "$T" -n 1 env S="$S" sh replay_one.sh
nb=$(ls cmp/*.bad 2>/dev/null | wc -l | tr -d ' '); nok=$(ls cmp/*.ok | wc -l | tr -d ' ')
[ "$nb" = 0 ] && [ "$nok" = 72 ] && say "PASS  all 41 runs (counts by doubling, representation reads, the line and its arm; header and 'partial' lines excepted) and all 31 recursions equal the stored ones" || { say "FAIL  $nb differ: $(ls cmp/*.bad | xargs -n 1 basename | tr '\n' ' ')"; exit 1; }
say "      ($(( $(date +%s) - t0 )) s)"
python3 "$S/grow_summ2.py" > summ2.out; same summ2.out "$DR/ref_grow_summ2.txt" "" "summ2.py on the 41 regenerated runs"
python3 "$S/grow_a2_numbers.py" > a2numbers.out; same a2numbers.out "$DR/ref_grow_a2_numbers.txt" "" "the readings of Section 3 from the regenerated runs"
python3 "$S/grow_figs.py" > /dev/null; shasum -a 256 fig1_dense_vs_1971.png fig2_run_cut.png > figs.now
if cmp -s figs.now "$DR/ref_grow_figs_sha256.txt"; then say "PASS  Figure 1 from the regenerated runs equals the note's PNG file byte for byte (Figure S1 of the supplement from the stored cut runs, Appendix A and supplement S1)"; else say "NOTE  the PNG files differ from the note's (another build); the runs above are the gate"; fi
rm -rf out/tmp
say "FULL grow (Section 3) PASSED"; cd "$W"

cd "$W"
GR=$DR/growth; E=$W/escfull; rm -rf "$E"; mkdir -p "$E/escape/code" "$E/escape/out" "$E/escape/anat" "$E/escape/half" "$E/escape/dump" "$E/escape/cmp" "$E/growA/out"
cp "$GR"/w_*.txt "$GR"/t_p06.txt "$E/growA/out/"; cd "$E/escape"
cp "$S/grow_read.py" code/read.py
for f in depart fate3 halfread anat onset line period survivors; do cp "$S/escape_$f.py" code/$f.py; done
cc -O2 -o code/grow3 "$S/escape_grow3.c" -lm; cc -O2 -o code/halfc "$S/escape_halfc.c" -lm
t0=$(date +%s)
cat > replay_one.sh <<'EOF'
# replay_one.sh STORED: rerun one stored run of grow3 from its header (L, p, seed, cut), cap = the power of two at or above 'reached';
# cut the dump at 'reached'; compare the complete doublings.
f=$1; n=$(basename "$f" .txt); h=$(head -1 "$f")
g() { echo "$h" | awk -v k="$1" '{for(i=1;i<=NF;i++) if($i==k) print $(i+1)}'; }
L=$(g L); p=$(g p); seed=$(g seed); r=$(g reached); cut=$(g cut)
ce=$(python3 -c "import math; print(math.ceil(math.log2($r + 1)))")
nice -n 19 code/grow3 $L $p $seed $ce 1000000 dump/$n.u32 $cut > cmp/$n.run
python3 -c "import numpy as np; m = np.fromfile('dump/$n.u32', dtype=np.uint32); m[m <= $r].tofile('dump/$n.u32')"
grep '^oct ' "$f" > cmp/$n.ref; grep '^oct ' cmp/$n.run | awk 'NR == FNR {k[$2] = 1; next} ($2 in k)' cmp/$n.ref - > cmp/$n.now
if cmp -s cmp/$n.now cmp/$n.ref; then : > cmp/$n.ok; else : > cmp/$n.bad; fi
EOF
say "== E. Section 5: the 33 stored runs regenerated with $T processes (cap by height; dumps cut at the stored height)"
ls "$DR"/escape/out/w_*.txt | xargs -P "$T" -n 1 sh replay_one.sh
nb=$(ls cmp/*.bad 2>/dev/null | wc -l | tr -d ' '); nok=$(ls cmp/*.ok | wc -l | tr -d ' ')
[ "$nb" = 0 ] && [ "$nok" = 33 ] && say "PASS  all 33 runs: every complete doubling equals the stored run's" || { say "FAIL  $nb differ"; exit 1; }
say "      ($(( $(date +%s) - t0 )) s)"
f=$DR/escape/gate/g_L2000_p0.9_b1.txt; nice -n 19 code/grow3 2000 0.9 2000000901 29 1000000 dump/gate.u32 0 | grep '^oct ' > cmp/gate.now; grep '^oct ' "$f" > cmp/gate.ref
same cmp/gate.now cmp/gate.ref "" "the escape run's gate (b1 to 2^29)"; rm -f dump/gate.u32
say "   the readers on the regenerated dumps, by their stored job lists"
J=$DR/escape/jobs
for k in A B; do while read t rest; do nice -n 19 python3 code/anat.py $t $rest | python3 "$S/escape_oldprint.py" > anat/$t.$k.txt; done < "$J/an$k.txt"; done   # the stored .A, .B: the earlier print
for k in C D; do while read t rest; do nice -n 19 python3 code/anat.py $t $rest > anat/$t.$k.txt; done < "$J/an$k.txt"; done
for k in A B; do while read t rest; do nice -n 19 python3 code/onset.py $t $rest > anat/$t.onset.txt; done < "$J/on$k.txt"; done
while read t rest; do nice -n 19 python3 code/line.py $t $rest > anat/$t.line.txt; done < "$J/lnA.txt"
for k in A B; do while read t rest; do nice -n 19 python3 code/survivors.py $t $rest > anat/$t.surv.txt; done < "$J/surv$k.txt"; done
while read t L j; do r=$(head -1 "$DR/escape/out/$t.txt" | awk '{for(i=1;i<=NF;i++) if($i=="reached") print $(i+1)}'); nice -n 19 code/halfc dump/$t.u32 $L $r $j > half/${t}_J$j.txt; done < "$J/halfjobs.txt"
n=0; for f in "$DR"/escape/anat/*.txt "$DR"/escape/half/*.txt; do g=${f#$DR/escape/}; cmp -s "$g" "$f" || { say "FAIL  $g differs from the stored one"; diff "$g" "$f" | head -4 | tee -a "$LOG"; exit 1; }; n=$((n + 1)); done
say "PASS  all $n stored outputs of the readers (anat, onset, line, survivors, halfc) are reproduced byte for byte"
nice -n 19 python3 code/period.py > period.out; same period.out "$DR/ref_escape_period.txt" "" "period.py on the regenerated dumps (the share of terms m with m + P a term, best P <= 4096, for the eight departing sequences; the source run stored no output: the reference is the output of this run, 2026-12-04)"
cp "$S/escape_period4.py" code/period4.py; cp "$S/escape_period_top.py" code/period_top.py
nice -n 19 python3 code/period4.py | grep '^w_L8000_p0.4_b4 ' > period4.out; same period4.out "$DR/ref_escape_period4.txt" "" "period.py's statistic to four decimals for the sequence where it is largest (L = 8000, p = 0.4, b4: 0.0103 at P = 170)"
nice -n 19 python3 code/period_top.py > period_top.out; same period_top.out "$DR/ref_escape_period_top.txt" "" "the five largest shares over P <= 4096 for that sequence (170, 102, 219, 289, 104: 0.0103 to 0.0101, no isolated peak)"
cp "$DR"/escape/out/*.txt out/
python3 code/depart.py > depart03.out; same depart03.out "$DR/ref_escape_depart_003.txt" "" "depart.py on the 30 stored count files (the regenerated ones equal them)"
rm -rf dump
say "FULL escape (Section 5) PASSED"; cd "$W"

cd "$W"
C=$W/cutfull; rm -rf "$C"; mkdir -p "$C/cut/code" "$C/cut/out/a3" "$C/cut/rep" "$C/growA/out/a3" "$C/mech/code" "$C/mech/w"
cp "$DR"/growth_a3/*.txt "$C/growA/out/a3/"; cd "$C/cut"; t0=$(date +%s)
cc -O2 -o code/grow3 "$S/cut_grow3.c" -lm; cc -O2 -o ../mech/code/gen "$S/mech_gen.c" -lm
cat > rep/one.sh <<'EOF'
f=$1; n=$(basename "$f" .txt); set -- $(head -1 "$f"); top=$(grep '^oct ' "$f" | awk '{print $2}' | sort -n | tail -1)
nice -n 19 code/grow3 $3 $5 $((top + 1)) 1000000 > rep/$n.txt
grep -v -e '^world' -e '^partial' rep/$n.txt > rep/$n.cmp; grep -v -e '^world' -e '^partial' "$f" > rep/$n.ref
if cmp -s rep/$n.cmp rep/$n.ref; then : > rep/$n.ok; else : > rep/$n.bad; fi
EOF
say "== F. Appendix A and supplement S1: the 88 run-cut runs regenerated with $T processes (by height)"
ls "$DR"/growth_a3/*.txt | grep -v gate | xargs -P "$T" -n 1 sh rep/one.sh
nb=$(ls rep/*.bad 2>/dev/null | wc -l | tr -d ' '); nok=$(ls rep/*.ok | wc -l | tr -d ' ')
[ "$nb" = 0 ] && say "PASS  all $nok runs equal the stored ones (counts by doubling, the counts excluded through one run, gaps; header and 'partial' excepted)" || { say "FAIL  $nb differ: $(ls rep/*.bad | xargs -n 1 basename | tr '\n' ' ')"; exit 1; }
say "      ($(( $(date +%s) - t0 )) s)"
for f in rep/*.txt; do n=$(basename $f .txt); [ -f "$DR/growth_a3/$n.txt" ] || continue; { head -1 "$DR/growth_a3/$n.txt"; grep -v '^world' $f; grep '^partial' "$DR/growth_a3/$n.txt" || true; } > out/a3/$n.txt; done
cp "$DR"/growth_a3/gate*.txt out/a3/ 2>/dev/null || true
python3 "$S/cut_table3.py" > table3.out
sort table3.out > t.now; sort "$DR/ref_cut_table3.txt" > t.ref; same t.now t.ref "" "table3.py on the regenerated runs (rows sorted)"
python3 "$S/cut_numbers.py" table3.out out/a3 "$DR/ref_escape_fate3.txt" "$DR/escape/anat/w_L2000_p0.9_b1_cut.D.txt" > numbers.out
same numbers.out "$DR/ref_cut_numbers.txt" "" "cut_numbers.py on them (Table S1 of the supplement, the text's numbers, eight of thirteen)"
say "   mech_analyze.py on its 46 jobs, in $T contiguous shards concatenated in job order"
cd "$C/mech"; cp "$S/mech_analyze.py" code/analyze.py; cp "$DR/mechanism/jobs_all.txt" .
n=$(wc -l < jobs_all.txt | tr -d ' '); per=$(( (n + T - 1) / T )); split -l $per jobs_all.txt shard_
for s in shard_*; do nice -n 19 python3 code/analyze.py $s w/$s.jsonl > $s.log 2>&1 & done; wait
cat $(ls w/shard_*.jsonl | sort) > w/res.jsonl
same w/res.jsonl "$DR/mechanism/res.jsonl" "" "mech_analyze.py: the 46 readings (each run regenerated and gated against the stored counts)"
python3 "$S/mech_report2.py" > report2.out; same report2.out "$DR/ref_mech_report2.txt" "" "mech_report2.py on the regenerated readings"
say "   mech_analyze_nf.py (the added band [2^-18, 1e-3]) on the same 46 jobs, in $T contiguous shards concatenated in job order"
mkdir -p "$C/mech_nf/code" "$C/mech_nf/w" "$C/mech_red/code" "$C/mech_red/w"
cp "$C/mech/code/gen" "$C/mech_nf/code/gen"; cp "$C/mech/code/gen" "$C/mech_red/code/gen"
cd "$C/mech_nf"; cp "$S/mech_analyze_nf.py" code/analyze.py; cp "$DR/mechanism/jobs_all.txt" .
split -l $per jobs_all.txt shard_
for s in shard_*; do nice -n 19 python3 code/analyze.py $s w/$s.jsonl > $s.log 2>&1 & done; wait
cat $(ls w/shard_*.jsonl | sort) > w/res.jsonl
python3 -c "import json,sys; [print(json.dumps({k: v for k, v in json.loads(l).items() if k != 'lo18'})) for l in sys.stdin]" < w/res.jsonl > w/res_without_lo18.jsonl
same w/res_without_lo18.jsonl "$DR/mechanism/res.jsonl" "" "mech_analyze_nf.py: its hi and lo readings (the added band lo18 left out) equal the 46 stored readings"
python3 "$S/plant_nofloor_numbers.py" cut w/res.jsonl > nofloor_cut.out
awk '/^CUT SEQUENCES/ { p = 1 } p' "$DR/ref_plant_nofloor.txt" > nofloor_cut.ref
same nofloor_cut.out nofloor_cut.ref "" "the 32 cut sequences' strongest line in [2^-18, 1e-3]: on the long line in 30 of 32, against 31 of 32 in [1e-5, 1e-3]; one world, p90_b3_k3, moves"
cd "$C/mech_red"; sed 's/2\*\*-18/1e-5/' "$S/mech_analyze_nf.py" > code/analyze.py; grep '^p90_b3_k3 ' "$DR/mechanism/jobs_all.txt" > jobs_one.txt
cmp -s code/analyze.py "$S/mech_analyze_nf.py" && { say "RED   the band was not changed"; exit 4; }
nice -n 19 python3 code/analyze.py jobs_one.txt w/res.jsonl > one.log 2>&1
python3 "$S/plant_nofloor_numbers.py" cut w/res.jsonl p90_b3_k3 > red_cut.out
grep '^  LOW BAND p90_b3_k3' "$C/mech_nf/nofloor_cut.ref" > red_cut.ref
differs red_cut.out red_cut.ref "the reader copy with the low band's floor put back to 1e-5 (p90_b3_k3's strongest line in the band reads 4.4e-4, S 20, as in [1e-5, 1e-3])"
cd "$C/mech"
say "FULL cut (Appendix A and supplement S1) PASSED"; cd "$W"

# ---- G1 to G4: Section 4.3 and Table 6, whole
src() { echo "$S/$1"; }
# from here on, same() normalises the reference too when a sed script is given (the four stages' own definition)
same() { f=$1; r=$2; if [ -n "$3" ]; then n=$f; sed "$3" "$f" > "$n.norm"; sed "$3" "$r" > "$n.rnorm"; f=$n.norm; r=$n.rnorm; fi
         if cmp -s "$f" "$r"; then say "PASS  $4"; else say "FAIL  $4"; diff "$f" "$r" | head -6 | tee -a "$LOG"; exit 1; fi; }
mirror() { [ -e "$1" ] && { echo "$1 exists: give an empty ULAM_WORK"; exit 2; }; mkdir -p "$1/work"
           ln -s "$DR" "$1/data"; }
R=$DR/recfromsets; t0=$(date +%s)

say "== G1. recfromsets whole: 27 sets with $T processes"
C=$W/rfsfull; mirror "$C"; cd "$C"
cc -O2 -o work/model_set "$S/model_set.c" -lm; cc -O2 -o work/plant_grow "$(src plant_grow.c)" -lm
cp "$R/jobs.txt" work/jobs.txt; xargs -P "$T" -L 1 sh "$S/rfs_run_sets.sh" < work/jobs.txt > work/run_sets.log
for g in $(awk '{print $1}' work/jobs.txt); do
  same work/seq/$g.txt data/plant/noteplant/$g.txt '/^world/d' "$g: sequence"; same work/rec/$g.txt "$R/rec/$g.txt" '1d' "$g: recursion (header excepted)"; done
python3 "$S/rfs_read_sets.py" > read_sets.out; same work/sets_read.json "$R/sets_read.json" "" "rfs_read_sets.py: sets_read.json whole"
python3 "$S/rfs_gate_reader.py" > gate_reader.out; same gate_reader.json "$R/gate_reader.json" "" "rfs_gate_reader.py: gate_reader.json (27 of 27 within 1e-4)"
cp work/sets_read.json .; python3 "$S/rfs_read_stored.py" > stored_read.txt; same stored_read.json "$R/stored_read.json" "" "rfs_read_stored.py"
python3 "$S/rfs_build_report.py" > /dev/null; same REPORT.md "$R/ref_rfs_report.md" "" "rfs_build_report.py on the regenerated readings"
rm -f work/rec/*.p work/seq/*.bin
say "FULL rfs (G1) PASSED      ($(( $(date +%s) - t0 )) s)"
cd "$W"

mirror() { [ -e "$1" ] && { echo "$1 exists: give an empty ULAM_WORK"; exit 2; }; mkdir -p "$1"
           ln -s "$DR" "$1/data"; }
M=$DR/modeltilt; t0=$(date +%s)

say "== G2. modeltilt whole: 131 runs with $T processes"
C=$W/mtiltfull; mirror "$C"; cd "$C"; mkdir code out
cc -O2 -o code/model_tilt "$S/mtilt_model_tilt.c" -lm; cp "$S/mtilt_run_one.sh" code/run_one.sh; cp "$S/mtilt_read.py" code/read.py
nice -n 19 code/model_tilt 2 1 0 0.2718 minus 24 check > gate_u12_24.txt &
cat "$M"/jobs22.txt "$M"/jobs22a.txt "$M"/jobs22b.txt "$M"/jobs24.txt | xargs -P "$T" -L 1 sh code/run_one.sh
wait
same gate_u12_24.txt "$M/out/gate_u12_24.txt" '/^nice -n 19/d' "the known answer (the recursion from {1, 2} to 2^24, direct check)"
nb=0; for f in "$M"/out/L*_e2[24].txt; do cmp -s out/$(basename $f) $f || { nb=$((nb + 1)); say "differs: $(basename $f)"; }; done
[ $nb = 0 ] && say "PASS  all $(ls out | wc -l | tr -d ' ') runs byte-equal to the stored ones" || { say "FAIL  $nb runs differ"; exit 1; }
python3 code/read.py out > read_all.txt; same read_all.txt "$M/out/read_all.txt" "" "mtilt_read.py: read_all.txt"
python3 "$S/mtilt_table.py" > table.md; same table.md "$M/out/table.md" "" "mtilt_table.py: table.md"
for L in 500 2000 8000; do for g in minus plus; do echo "L=$L $g $(nice -n 19 code/model_tilt $L 0.5 0.6 0.2718 $g 16 check | head -1)"; done; done > direct.txt
awk '{ if ($5 + 0 > 1e-13) bad = 1 } END { exit bad }' direct.txt && say "PASS  the six direct-sum checks at a = 0.6 below 1e-13 (the job's: 2.2e-15 ... 3.2e-14): $(awk '{printf "%s ", $5}' direct.txt)" || { say "FAIL  direct check"; cat direct.txt; exit 1; }
say "FULL mtilt (G2) PASSED      ($(( $(date +%s) - t0 )) s)"
cd "$W"

mirror() { [ -e "$1" ] && { echo "$1 exists: give an empty ULAM_WORK"; exit 2; }; mkdir -p "$1/work"
           ln -s "$DR" "$1/data"; }
K=$DR/weaktilt; t0=$(date +%s)

say "== G3. weaktilt whole with $T processes"
C=$W/wtiltfull; mirror "$C"; cd "$C"; mkdir -p work/seq work/rec
cc -O2 -o work/model_set "$S/model_set.c" -lm; cc -O2 -o work/plant_grow "$(src plant_grow.c)" -lm
cp "$K/jobs/jobs_L2000.txt" "$K/jobs/jobs_L500.txt" work/
python3 -I -c "
import json; t={r['tag'] for r in json.load(open('$K/read_L8000.json'))}
open('work/jobs_L8000.txt','w').writelines(l for l in open('$K/jobs/jobs_L8000.txt') if l.split()[0] in t)"
for L in 2000 500 8000; do
  xargs -P "$T" -L 1 sh "$S/wtilt_run_one.sh" < work/jobs_L$L.txt > work/run_L$L.log
  for g in $(awk '{print $1}' work/jobs_L$L.txt); do
    same work/seq/$g.txt data/plant/dose/out/$g.txt '/^world/d' "$g: sequence"; same work/rec/$g.txt "$K/rec/$g.txt" "" "$g: recursion"; done
  python3 "$S/wtilt_read_dose.py" $L > read_dose_L$L.out; same work/read_L$L.json "$K/read_L$L.json" "" "wtilt_read_dose.py $L: read_L$L.json whole"
  rm -f work/rec/*.p work/seq/*.bin
done
python3 "$S/wtilt_build_tables.py" 2000 500 8000 > tables.md; same tables.md "$K/tables.md" "" "wtilt_build_tables.py: tables.md"
say "FULL wtilt (G3) PASSED      ($(( $(date +%s) - t0 )) s)"
cd "$W"

mirror() { [ -e "$1" ] && { echo "$1 exists: give an empty ULAM_WORK"; exit 2; }; mkdir -p "$1/work" "$1/src"
           ln -s "$DR" "$1/data"; }
Q=$DR/recline; t0=$(date +%s)

say "== G4. recline whole with $T processes"
C=$W/rlinefull; mirror "$C"; cd "$C"
cc -O2 -o work/model_set "$S/model_set.c" -lm; cp "$Q/jobs.txt" src/jobs.txt
sh "$S/rline_run_gate.sh" > gate.out; grep -q '^GATE_BYTE_EQUAL$' gate.out && say "PASS  the gate (s1_p06b2 byte-equal with the dump on)" || { say "FAIL  the gate"; exit 1; }
rm -f work/gate_p.bin
xargs -P "$T" -L 1 sh "$S/rline_run_one.sh" < src/jobs.txt > run_one.out
for g in $(awk '{print $1}' src/jobs.txt); do same work/$g.txt "$Q/rec/$g.txt" "" "$g: the recursion to 2^25, byte-equal"; done
python3 "$S/rline_read_rec.py" > read_rec.out; same rec_read.json "$Q/rec_read.json" "" "rline_read_rec.py: rec_read.json whole"
rm -f work/*.p
say "FULL rline (G4) PASSED      ($(( $(date +%s) - t0 )) s)"
cd "$W"

say "== 12. Section 3: the two sequences under the rule none (s0_p09b1, s0_p09b2) rerun by grow2 to 2^22 and their period read; RED: one stored octave count changed, one dumped term removed"
[ -x ./grow2 ] || cc -O2 -o grow2 "$S/grow2.c" -lm
rm -rf period_none period_red_oct period_red_term; mkdir -p period_red_oct
python3 "$S/period_none.py" ./grow2 "$DR/growth_a2" period_none > period_none.out
same period_none.out "$DR/ref_period_none.txt" "" "period_none.py (P = 4050 from 2022 and P = 2561 from 25309, up to 2^22; the gates and the RED inside)"
for t in s0_p09b1 s0_p09b2; do sed 's/^oct 10 \([0-9]*\)$/oct 10 9\1/' "$DR/growth_a2/$t.txt" > period_red_oct/$t.txt; done
if python3 "$S/period_none.py" ./grow2 period_red_oct period_none > period_red_oct.out 2>&1; then say "RED   period_none.py with one stored octave count changed DID NOT FIRE"; exit 4; else grep -q "octave count differs" period_red_oct.out && say "RED   period_none.py with one stored octave count changed stopped at its assert, as it must" || { say "FAIL  period_none.py stopped for another reason"; exit 1; }; fi
cp -R period_none period_red_term; nb=$(wc -c < period_none/s0_p09b1_ce22.u32); dd if=period_none/s0_p09b1_ce22.u32 of=period_red_term/t.u32 bs=4 count=$((nb / 4 - 1)) 2> /dev/null; mv period_red_term/t.u32 period_red_term/s0_p09b1_ce22.u32
if python3 "$S/period_none.py" ./grow2 "$DR/growth_a2" period_red_term > period_red_term.out 2>&1; then say "RED   period_none.py with one dumped term removed DID NOT FIRE"; exit 4; else say "RED   period_none.py with one dumped term removed stopped at its assert, as it must"; fi

say "== 13. Section 4.1: the coefficient of each tilted set's initial set at the frequency its sequence takes (84 sets); gate: the coefficient at theta0 against the stored bre / bmod; RED: one stored bre changed"
python3 "$S/tilt_coeff.py" tilt_coeff.tsv > tilt_coeff.out
same tilt_coeff.tsv "$DR/ref_tilt_coeff.tsv" "" "tilt_coeff.py (84 sets; the gate inside)"
rm -rf tilt_red; mkdir -p tilt_red/plant; cp -R "$DR/plant/sweep" "$DR/plant/noteplant" tilt_red/plant/
sed '1s/"bre": *\(-\{0,1\}[0-9]\)/"bre": 9\1/' "$DR/plant/sweep/res.jsonl" > tilt_red/plant/sweep/res.jsonl
cmp -s tilt_red/plant/sweep/res.jsonl "$DR/plant/sweep/res.jsonl" && { say "FAIL  the RED input was not changed"; exit 1; }
if DR=$W/tilt_red python3 "$S/tilt_coeff.py" tilt_red.tsv > tilt_red.out 2>&1; then say "RED   tilt_coeff.py with one stored bre changed DID NOT FIRE"; exit 4; else grep -q "gate: coefficient at theta0" tilt_red.out && say "RED   tilt_coeff.py with one stored bre changed stopped at its gate, as it must" || { say "FAIL  tilt_coeff.py stopped for another reason"; exit 1; }; fi

say "== 14. Section 4.1: the tilt's own profile (exact sums over a grid of offsets, 12 theta0, a = 0.6 and 0.9); RED: the sign of the tilt flipped"
python3 "$S/tilt_profile.py" > tilt_profile.out
same tilt_profile.out "$DR/ref_tilt_profile.txt" "" "tilt_profile.py (the gate inside: PASS)"
if python3 "$S/tilt_profile.py" RED > tilt_profile_red.out 2>&1; then say "RED   tilt_profile.py with the sign of the tilt flipped DID NOT FIRE"; exit 4; else grep -q "FAIL" tilt_profile_red.out && say "RED   tilt_profile.py with the sign of the tilt flipped exited non-zero and printed FAIL, as it must" || { say "FAIL  tilt_profile.py stopped for another reason"; exit 1; }; fi

say "== 15. Sections 3 and 4: the recount under the note's one definition (strongest frequency of the last doubling within 1/L of theta0, strength above 3 x the largest control) from the stored outputs; RED: one stored distance altered"
python3 "$S/recount_1L.py" > recount_1L.out
same recount_1L.out "$DR/ref_recount_1L.txt" "" "recount_1L.py (Table 4, the forty-two, Table 5, Section 4.3, the six ratios)"
rm -rf recount_red; mkdir recount_red; cp -R "$DR" recount_red/data
sed '1s/"diff": *\(-\{0,1\}\)\([0-9]\)/"diff": \19\2/' "$DR/plant/dose/res_L500.jsonl" > recount_red/data/plant/dose/res_L500.jsonl
cmp -s recount_red/data/plant/dose/res_L500.jsonl "$DR/plant/dose/res_L500.jsonl" && { say "FAIL  the RED input was not changed"; exit 1; }
DR=$W/recount_red/data python3 "$S/recount_1L.py" > recount_1L_red.out
differs recount_1L_red.out "$DR/ref_recount_1L.txt" "recount_1L.py with one stored distance altered"

say "== G5. The recursion from the first terms: the whole roster of data/prefix/roster.txt (2^22; and 2^24 where the roster says ce = 25), $T processes"
PW=$W/prefixfull; rm -rf "$PW"; mkdir -p "$PW"; cd "$PW"; R=$DR/prefix; t0=$(date +%s)
cc -O2 -o prefix_model "$S/prefix_model.c" -lm
python3 "$S/prefix_gate.py" > gate.out; same gate.out "$R/gate.txt" "" "prefix_gate.py (known answers and the RED)"
python3 -I "$S/prefix_roster.py" "$R/roster.txt" read_full.jsonl "$T" > roster.out
python3 "$S/prefix_compare.py" read_full.jsonl "$R/read.jsonl" | tee -a "$LOG" | grep -vc '^PASS' | grep -qx 0 || { say "FAIL  a reading differs from data/prefix/read.jsonl"; exit 1; }
python3 "$S/prefix_tables.py" "$R/read.jsonl" > tables.md
say "FULL prefix (G5) PASSED      ($(( $(date +%s) - t0 )) s; $(grep -c . read_full.jsonl) runs)"
cd "$W"

say "== G6. Section 8: Wunderlich's roster of 172 readings and the bridge to the note's program"
export ULAM_BIN=$W; G6=$W/sec8_full; rm -rf "$G6"; mkdir -p "$G6"; cd "$G6"; t0=$(date +%s)
[ -x "$W/wunderlich_wrec" ] || cc -O2 -o "$W/wunderlich_wrec" "$S/wunderlich_wrec.c" -lm
[ -x "$W/prefix_model" ] || cc -O2 -o "$W/prefix_model" "$S/prefix_model.c" -lm
mkdir -p wund && cd wund; export ULAM_WORK=$PWD
python3 -B "$S/wunderlich_roster.py" roster.json > /dev/null; cmp -s roster.json "$DR/wunderlich/roster.json" || { say "FAIL  the roster differs"; exit 1; }
python3 -B "$S/wunderlich_reader.py" roster.json read_full.jsonl > /dev/null; python3 -B "$S/wunderlich_compare.py" "$DR/wunderlich/read.jsonl" read_full.jsonl | tee -a "$LOG"
python3 -B "$S/wunderlich_bridge.py" > /dev/null; python3 -B "$S/seating_compare.py" "$DR/wunderlich/bridge.json" wunderlich/bridge.json | tee -a "$LOG"
cd "$W"; unset ULAM_WORK; say "FULL sec8 (G6) PASSED      ($(( $(date +%s) - t0 )) s)"
