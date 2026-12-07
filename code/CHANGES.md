# Changes to the programs

Every program in `src/` is a copy of the program that produced the printed numbers. No algorithm was changed. The changes are of five kinds
only: paths and data names turned into arguments or environment variables, neutral file names (the files are flattened into one folder, so
each name carries the topic as a prefix), comments and printed labels naming internal items deleted or reworded, the removal of everything
that would ship or print data of the classical start U(1, 2) beyond what the programs regenerate, and the small additions listed at the end.

Environment variables (all optional): `ULAM_WORK` (the work folder of the run scripts, default `./work`), `ULAM_BIN` (folder of the compiled
`nested_gen`, read by `nested_certs.py`; default `.`), `ULAM_BITS` (folder of the bitsets `u{a}_{b}.bits`, read by `torus_common.py`; default
`./bits`), `ULAM_FIGS` (folder the figures are written to; default `.`), `DR` (the data folder, read by two inline checks of the run scripts).
The scripts of the random starts and of the nested rule read and write `out/...` relative to the folder they are run in.

| file (here <- earlier name) | change |
|---|---|
| `ulamgen.py`, `grow.c`, `nested_gen.c` (+ header word), `nested_period.py` (usage line), `nested_formula.py`, `grow_read.py`, `grow_table.py` (import line), `reader1_karp.py`, `reader1_gen.py` | none, except: `nested_gen.c` first comment word (`gen.c` -> `nested_gen.c`); `nested_period.py` usage line; `grow_table.py`, `grow_coincide.py`, `grow_fates.py`, `grow_closure.py`: `sys.path.insert(0, 'code'); from read import ...` -> `from grow_read import ...` |
| `runbound_check_all.py` <- `check_all.py` | docstring (no page name); a comment and the printed labels an internal prefix of `RED ...` removed and an internal label before `(m+1)/(L+3m-2)` removed; usage line. The stored reference output carries the same replacements (made by `sed`) |
| `runbound_check_fixes.py` <- `check_fixes.py` | docstring and the printed labels three internal labels -> `the list exact` / `the list exact` / `the density at L`; the names in `bad.append(...)` likewise. The stored reference output carries the same replacements |
| `runbound_check_e.py`, `runbound_admissible_dp.py` <- `check_e.py`, `admissible_dp.py` | one docstring phrase each (a file name; a row's name deleted). `runbound_check_e.py` reads `out_admissible_dp.txt` from the working folder (run `runbound_admissible_dp.py 13` first) |
| `reader1_checks.py`, `reader1_eq_seeds.py`, `reader1_seeds.py`, `reader1_gen.py` <- `checks.py`, `eq_seeds.py`, `seeds.py`, `gen.py` | the import `from gen import gen` -> `from reader1_gen import gen`. These four and `reader1_karp.py` are the scripts of the first independent reader of the run bound |
| `reader2_check.py`, `reader2_window.py` <- `mycheck.py`, `mywindow.py` | a header comment; the printed label an internal label -> `list for B=1..r (`; a comment naming an internal label. The second independent reader's scripts. Stored reference output with the same label replacement |
| `grow2.c`, `model.c` | one comment each (a name of an internal check; `as given in the brief` -> `as given in the note`) |
| `grow_closure.py` <- `closure.py` | the world file is the first argument (default `out/t_p06.txt`); import line |
| `grow_check_conv.py`, `grow_fourier.py` | none |
| `ugen.c` | two comment phrases (an internal verification name; a path) |
| `nested_certs.py` <- `certs.py` | import line; the generator is found in `$ULAM_BIN` (it was `./code/gen`); the usage line |
| `nested_check.py`, `nested_run_checks.py`, `nested_brute.py` <- `check.py`, `run_checks.py`, `brute.py` | import lines (`from check import check` -> `from nested_check import check`), docstrings (page and file names) |
| `offset_gen.c` <- the survey generator | the first comment line shortened (`... as lib/rules_variants.py` deleted) |
| `offset_gen.py` <- the generation step of the offset table | The function `run` and its helpers are copied unchanged; the driver that took the starts from stored runs and from a validation list is replaced by a loop over the 779 starts `31 <= b <= 60`, `3 <= a < b`, coprime (the starts `a = 1, 2` are not generated); the folders are arguments; the optional arguments `START_INDEX STRIDE` split the loop between processes |
| `offset_analyse.py` | The table of the offset law (Table 5) needs only the 779 starts of `offset_gen.py`. The loading of stored runs for `b <= 30` (they are not part of this package), the second half of the class map for them, the three further analyses (the minimum offset, the share against `ab`, the starts with `a = 1, 2`) and `scipy` are removed; what remains is the class map, the test of the law on the 280 quasicrystals, the null (the same seed 345, the same draws), and the table `starts.tsv` without the column `src`. Printed lines of the stored log for this block are reproduced byte for byte; the first two printed lines and the last line (`q = b: smallest a`) are new |
| `dia_count.py` | docstring; the data folder and `lines_refit.json` are arguments; the classical start is removed everywhere (from `LINES`, from the reader checks and from the one-line block); `list(mem[:8])` and `list(pick)` printed as lists of `int` (the stored log printed `np.int64(...)`; the stored reference carries the same replacement); a printed label (`own rhombus (ADDED, the record's family)` -> `own rhombus (the family of rhombi)`), the header of the last block (`...and the classical start` deleted). All numbers unchanged |
| `torus_common.py` <- `common.py` | docstring; the bitset folder from `$ULAM_BITS`; the line of the classical start deleted from `LINES` |
| `draw34.py` | the import (`torus_common`); the output folder from `$ULAM_FIGS` |
| `classical_identity.py` | removed: its output is superseded by `classical_split_decades.py` (the stored-range numbers up to 268 553 are the first two decades there) |
| `classical_split_decades.py` | the data path arguments (`BITS` only); the stored list `data/ulam.npy` is not read (the 20000-term gate is the sha256 of step 1); the hard-coded line E/D and the loop that placed the integers are replaced by `fit_theta` of `classical_fit.py` (new) and exact uint64 places; the printed line `line theta` shows the fitted value |
| `draw5.py` | the two-panel version: the import; the output folder from `$ULAM_FIGS`; the arguments `TERMS.npy DUMP24.u32 FREQ5.json`; the hard-coded line E/D replaced by the fit of `classical_fit.py` from the members up to 10^7 (printed with 12 significant digits, as in the note; changed 2026-12-04 from 10); the writing of the table of the left panel's points deleted; the right panel's table, the caption numbers and the figures are written to `$ULAM_FIGS`; a phrase of the caption-numbers text naming a brief deleted |
| `grow_control_spread.py` <- the control-spread script of the right panel | the input is the dump of the world (the octave (2^23, 2^24] is cut inside) instead of a table of points; a signature line deleted |
| `grow_freq5.py` <- the frequency scan of the right panel | the input and output files are arguments |
| `draw34.py` (second line of the table) | also the later wording of the labels (phase instead of place); in `draw5.py` and `draw34.py` the PDF is saved with `metadata={'CreationDate': None}` so that its bytes do not depend on the date |
| `nested_formula.py` | the statement F4 is now read on the sequence A below 6s + 8 built from the certificate (E and the periodic part), not on the set E of exceptions alone: it asked E to contain the blocks, which lie partly in the periodic part at s = 2, 3 (n0 = 13, 17 against the odd block from 15, 19). Stored reference output replaced (all F1..F4 True) |

## Added (new code, small)

- `classical_fit.py` (about 40 lines): the fit of the line of the classical start from its terms (bisection on the sign of the derivative of |sum|^2 in a bracket of 3e-9 about Steinerberger's printed value, integer X / 2^64) and the exact places.
- `grow_replay.py` (about 25 lines): runs `grow.c` with the cap set by height from a stored run's top doubling and compares it with the
  stored file line by line (the header and the `partial` lines are ignored; a `pairs_r` line is ignored when the stored file has none).
  With a third argument the seed is changed by that amount, which makes the comparison fail (a RED).
- `offset_compare.py` (about 20 lines): compares the generated starts with the stored rows (class, beta to 10 decimals, |S|, share).
- `runbound_classical_span.py` (about 10 lines): the least span of three consecutive terms from 6 on of the classical start up to 60 000
  (value, number of times, first triple). The earlier computation of this number was an inline command of a reader and was not kept as a
  script; this is a new script.
- `u12_split_sensitivity.py` (about 110 lines; added 2026-12-04): the split by decade of U(1, 2) at the line as printed in the note (twelve digits, taken as an exact rational) and the count of the terms of [10^6, 10^7) outside the arc over theta +- 2e-10, by an exact sweep of the crossings (fractions), with a rule gate by an FFT recount and a RED.
- `dia_perm5.py` (about 40 lines; added 2026-12-04): the permuted control of `dia_count.py` (the second phase permuted among the terms of [10^6, 10^7]) with five draws per start, seed 20261204, and the un-permuted shares as the gate on the bitsets.
- `u57_fig3.py` and `u57_strip.py` (about 130 and 75 lines; added 2026-12-04): Figure 3 (U(5, 7) on the summand torus; the frequency read from the terms by the same reader as the authors' figure script) and Figure 4 (the strip, n <= 2000), from the bitsets of `ugen`; each with its caption numbers, a rule gate and RED options (`--shift`, `--drop`). Figure 4 prints the terms of U(1, 2) outside the arc only as a sha256 of the list.
- `draw34.py` (changed 2026-12-04): the old Figure 3 (U(7, 15)) is no longer in the note and was removed; the script now draws only the two-frequency torus of U(13, 17). Its two printed lines were removed from `ref_draw34.txt` and the PNG hash of the old figure from `ref_figs_sha256.txt`; the U(13, 17) line and hash are unchanged.
- `plant_numbers.py` (new, 2026-12-04): computes the numbers of Section 4 that were read directly off the readings (the counts of Table 4, the arc's condition about either centre, the medians of Table 5, the sweep's counts).
- `run_reduced.sh`, `run_full.sh`: the commands. Inline Python (a few lines each) makes the 20000-term list from the generator's bitset,
  its hash and a changed copy (a RED), flips one bit of a copy of a bitset (a RED), compares the lines of `dia_count.py` with `table48.tsv`
  and `control99.tsv`, compares the certificates with the stored ones and removes one class of a certificate (a RED), and changes one
  start's class (a RED).
- `data/ref_*.txt`, `data/nested/*`, `data/growth/*`, `data/ref_offset_starts.tsv`, `data/table48.tsv`,
  `data/control99.tsv`, `data/lines_refit.json`: stored outputs and small tables (see README, "Reference files"). `control99.tsv` is the
  stored table without the three rows of the start U(1, 2), U(1, 3) and U(1, 5). No file holds terms, positions or lags of the classical
  start: the only data about it are the sha256 of its first 20000 terms, the hashes of its figures' PNG files and points, and the shares
  and counts printed for it in the note, up to 10^7 (`ref_classical_split_decades.txt`, `ref_u12_split_sensitivity.txt` and the
  references of Figures 3 and 4).

## Section 4 (added 2026-12-04)

- `plant_grow.c`, `plant_analyze.py`, `plant_own.py`, `plant_arc.py`, `plant_sweep_an.py`, `plant_sweep_table.py`, `plant_dose_table.py`: byte-identical copies of the programs that produced Section 4's outputs (grow.c, analyze.py, own.py, arc.py, an.py, mk.py, make_result.py). `plant_grow.c` differs from `grow.c` in one place only, the draw of the initial set (each n in [1, L] kept with probability p(1 + s a cos 2 pi theta0 n); env PT, PA, PS).
- `plant_dose_an.py` (dose_an.py): one comment reworded (it named an internal file); the code is unchanged. Its table `U` is the decreasing curve of Section 3 (density on each doubling), used to classify a sequence as on the curve.
- The programs keep their relative paths (`../noteplant_repro/own_cols.txt` and the like); the run scripts copy them into that layout under their original names.
- The first line of each per-sequence file carries the run time and is not compared.

## Printed labels (2026-12-04)

- `reader2_check.py`: its first output line, the terms of U(1, 2) up to 120 (the reader's known answer), is labelled in the reference `U(1,2) to 120 (the first terms of OEIS A002858):`; the run script applies the same replacement by `sed` before comparing. The program is unchanged.

## Appendix A (added 2026-12-04)

- `cut_grow3.c`, `cut_table3.py` (byte-identical to the source run's grow3.c and table3.py; this grow3.c differs from Section 5's, staged there as escape_grow3.c), `mech_gen.c`, `mech_analyze.py`, `mech_report2.py`, `mech_gate_fft.py` (byte-identical to the source run's code).
- `cut_numbers.py`: new; it reads Table 8 and the text's numbers ('eight of thirteen', 2.16e-4, 0.64 to 0.69, the shares excluded through one run) off the stored runs, where the source run's report held them only in prose.
- The source runs were stopped at 30 s; the runs here replay each to the height of its top complete doubling, so every count equals the stored one and the time does not.
- Two files of Section 5's data (`ref_escape_fate3.txt`, `escape/anat/w_L2000_p0.9_b1_cut.D.txt`) are read by `cut_numbers.py` and are added with this section.

## Section 3 (added 2026-12-04)

- `grow_model_pn.c` (the source run's model.c plus one print line), `grow_summ2.py`, `grow_figs.py` (it draws Figures 1 and 6): byte-identical to the source runs' files.
- `grow_closure_refine.py`: the source run's refine_ext.py with its two absolute paths made relative; otherwise verbatim.
- `grow_numbers.py`, `grow_ratios.py`, `grow_a2_numbers.py`: new; they compute the numbers of Section 3 that the source runs' reports held only in prose.
- `data/growth_a2/`: the 41 runs of the second program and the 31 recursions from the same initial sets. Every run from the initial set {1, 2}, or from {1, ..., 4} which gives the same sequence, is left out with its recursion, and the summary and the readings are rebuilt without them; `data/growth_a2_jobs/` still lists those jobs, as commands only. `data/closure/out26.txt` is the 1971 model's own recursion and holds no term of any sequence.
- The second program's one-run gate of step 7 now reads `data/growth_a2/s1_p06b1.txt`; the identical copy `data/growth_a2_s1_p06b1.txt` is removed.

## Removed with material that left the note (2026-12-04, draft 20)

- `wrec.py`, `data/ref_wrec.txt` and step 6 of `run_reduced.sh`: Wunderlich's recursion iterated from p(k) = 1/log k is no longer in the note.
- `data/growth/planted_det_c3.txt`, `data/growth/planted_rnd_c3_s7.txt` and their two comparisons in step 7: the planted worlds with c/sqrt(N) terms are no longer in the note (`grow.c` keeps the mode; the program is unchanged).
- The map rows for the parents near 0.19n and 0.81n, the shares with an element of the initial set as a summand, the model's 11.35, the strip's counts 169 and 224 and the starts m = 9: no longer in the note. The programs that print them are unchanged; their outputs still hold those lines.
- The figure and table numbers in the run scripts' labels and in README follow the note of 2026-12-04; the comments of `u57_fig3.py` and `u57_strip.py` keep an earlier draft's numbers (3 and 4 for the note's Figures 2 and 3).

## Section 5 (added 2026-12-04)

- `escape_grow3.c`, `escape_halfc.c`, `escape_depart.py`, `escape_fate3.py`, `escape_anat.py`, `escape_onset.py`, `escape_line.py`, `escape_period.py`, `escape_survivors.py`, `escape_halfread.py`: byte-identical to the source run's programs. Its read.py is `grow_read.py`.
- `escape_numbers.py`: new; it computes the numbers of Section 5 from the stored runs and readers' outputs. `escape_oldprint.py`: new; a print filter. The stored anat/*.A.txt and *.B.txt were written before the last edit of anat.py, which changed only the print of the line's theta, and the filter restores that print.
- `escape_period4.py`: `escape_period.py` with its last print widened from three to four decimals (the one change). `escape_period_top.py`: new; the five largest shares over P <= 4096 for the sequence where the share is largest, by the same arrays and formula. The source run stored no output of period.py; `ref_escape_period.txt` (three decimals), `ref_escape_period4.txt` and `ref_escape_period_top.txt` are the outputs of 2026-12-04, from runs regenerated and gated on the stored counts.
- The member dumps (about 30 MB) are not stored; part E regenerates them and deletes them at the end.
- `run_full.sh` (2026-12-04): two counts compared as strings now strip the spaces `wc -l` prints on macOS (parts A and B); the first whole run stopped there with 'only 72 of 72 replays equal'.
- `grow_figs.py` (2026-12-04): the two lines that wrote an embedded title above each figure ('Fig. 1. ...', 'Fig. 2. ...') are removed; nothing else is changed. Figures 1 and 6 of the note are this program's output; `ref_grow_figs_sha256.txt` holds the new hashes (the figures drawn from the stored runs, before and after the change, on the same numpy / matplotlib build).

## Section 4.3 and Table 6 (2026-12-04, draft 24): four new stages
- New programs, each byte-identical to the one its run of 2026-12-04 used, or differing only in its absolute paths (the run's folder made `.`, the data folders made `data`): `model_set.c` and `model_set.diff` (model.c and three lines: a basis read from a byte file); `rfs_run_sets.sh`, `rfs_read_sets.py`, `rfs_gate_reader.py`, `rfs_read_stored.py`, `rfs_build_report.py` (recfromsets); `mtilt_model_tilt.c`, `mtilt_run_one.sh`, `mtilt_read.py` (its reference file pointed at data/closure/out26.txt, the same bytes), `mtilt_table.py`, `mtilt_noise_coef.py` (modeltilt); `wtilt_build_tables.py`, `wtilt_run_one.sh`, `wtilt_read_dose.py`, `wtilt_fig1_read.py`, `wtilt_wait_then_run.sh` (weaktilt; the last a record of the L = 8000 driver); `rline_run_gate.sh`, `rline_run_one.sh`, `rline_run_seq.sh`, `rline_read_rec.py`, `rline_read_seq.py` (recline).
- New stored outputs: `data/recfromsets/`, `data/modeltilt/`, `data/weaktilt/`, `data/recline/` (no dumps: member lists, recursion values and basis files are regenerated). Line 1 of 29 stored recursions printed the job's absolute basis path; the folder part of that path is cut (the gates skip line 1).
- `run_reduced.sh` gains steps 11a to 11d and `run_full.sh` parts G1 to G4. From those steps on, `same FILE REF SED LABEL` applies the sed script to the reference as well (the four stages' own definition; the earlier steps keep theirs).
- Printed labels renumbered to draft 24, where a new Table 6 enters: the offset table is Table 7 (was 6), the run-cut table Table 9 (was 8).
- `interactive/index.html` (the repository's, not the package's): its δ is labelled '(the δ of Table 7 of the note)'. On the 280 stored starts, wherever the page prints δ (210) it equals the table's δ; on the other 70 it prints none.

## The cut of draft 29 (2026-12-05): Appendix A's experiments to the supplement
- The note moved its run-cut experiment (Table 9 and Figure 6), the bound for a run elsewhere (Proposition A.3), the proof of Proposition A.2 (Appendix B), the closure of the model and the ten further frequencies into a supplement, `supplement/note_supplement.pdf`, verbatim: Table 9 is its Table S1, Figure 6 its Figure S1, Proposition A.3 its Proposition S1.1.
- Printed labels only: `run_full.sh` (part F's header and say lines, the figure line), `run_reduced.sh` (step 8b's say lines; 'the one leaving' → 'the one rising above the curve', as in the note), the header of `src/cut_numbers.py`, and the README rows. No program's logic, input or reference changed; the whole runs stand.

## Draft 30 (2026-12-06): the corrections of an outside read and of a reference check
- New printed lines; in each reference the diff against draft 29 is exactly the added lines, and no other line moves:
  - `escape_numbers.py`, three lines. In (d): 'the doubling before the last' (the local exponent on the doubling before the last, and the sequences where it is below 1), and 'from J to the top doubling', which reads `half/*_J*.txt` (the factor by which `distinct_a_leL` and `born_small` of `escape_halfc.c` change from the departure to the top doubling). In (f): the 20 uncut sets among the 22, and the names of the other 2 (two cut sets of supplement S1). Its header names the half files it now reads. Reference: `ref_escape_numbers.txt`.
  - `runbound_check_all.py`, one line after the first: of the 278 sets, those containing 1, split by the length r of the run 1, ..., r, and those not containing 1. Reference: `ref_runbound_check_all.txt`.
  - `grow_fates.py`, one line: the curve's values U_j to five digits (the line above prints four). Reference: `ref_grow_fates.txt`.
  - `escape_period_top.py`, one line: the five largest shares as exact counts of the 103 072 members read (P = 170: 1 061, 1.0294 per cent, which decides Section 5's 'at most 1.03 per cent'; the line above prints 0.0103). Reference: `ref_escape_period_top.txt`, read again from the stored member list of that run; part F E regenerates the list and compares it.
  - `cut_numbers.py`, one line after 'on their top doubling: at most 0.0011 (0.11 per cent)': the same maximum as an exact count, 22 of the 19 998 non-terms drawn (0.110011 per cent, p90_b5_k12). It exceeds 0.11 per cent, so the supplement's bound now reads 'at most 0.12 per cent'.
  - `cut_numbers.py`, one line after 'initial sets with runs of 50 or more': the shares of non-terms excluded through one run to four digits, by doubling (0.4832 .. 0.9069 on (2^12, 2^13], 0.0000 .. 0.6047 on the next). The line above prints 0.605, which cannot decide the second figure; the supplement now prints 0.00 to 0.60 (it printed 0.61). Reference: `ref_cut_numbers.txt`.
- A digit: `rfs_build_report.py` printed the curve's value on (2^21, 2^22] in `closure/out26.txt` as 1.4076e-3; that file gives 2951.800611 / 2^21 = 1.40753e-3, so 1.4075e-3. The same change is in `recfromsets/ref_rfs_report.md` and in the stored `recfromsets/REPORT.md`.
- Internal names and paths removed; no number and no reading changes:
  - `offset_analyse.py`: two internal names are now `half_k` and `k_is_half_b`, and its printed label now reads "k' is the analogue of k with a and b exchanged" (also in `ref_offset_analyse.txt`). Run on the same 779 starts, the old and the new program give the same tables and outputs that differ only in that label.
  - `grow_closure_refine.py` and `closure/ext_const.txt`: the labels of the expansion's columns are now `ext`/`extA` (the same width as before), and its functions `ext_*`. The usage line and one comment changed. The source of 'measured 11.40' is named as its file, in the program and in `closure/refine_const.txt` and `closure/ext_const.txt`.
  - Comments in `escape_fate3.py`, `grow_model_pn.c`, `mech_gen.c`, `escape_period_top.py` and `wtilt_run_one.sh`. `mech_gen.c` is described as a copy of `cut_grow3.c` with changes, not as a byte copy.
  - The stored reports `modeltilt/REPORT.md`, `recline/REPORT.md`, `weaktilt/head.md`, `weaktilt/REPORT.md`, `weaktilt/fig1.md` and `recfromsets/REPORT.md`, and the text that `rfs_build_report.py` writes (`recfromsets/ref_rfs_report.md`), lose:
    - internal job folders and their names;
    - our internal words for the steps of the work.
  - `weaktilt/fig1.md` and `weaktilt/REPORT.md` named the hash of the figure file of that date as the note's figure. The note's figure is the one in `ref_grow_figs_sha256.txt`.
  - `run_reduced.sh`: one say line now names Figure 1 and Figure S1 of the supplement.
- `plant_analyze_nf.py`, `plant_dose_an_nf.py`, `plant_sweep_an_nf.py`, `mech_analyze_nf.py`, `plant_nofloor_numbers.py` (new, 2026-12-06): the readers of Section 4 with the lower limit of the search for the strongest frequency 1e-3 replaced by 2^-18 (one line each; the cut sequences' reader adds the band [2^-18, 1e-3] as the key `lo18`; `plant_nofloor.diff` is the diff against `plant_analyze.py`, `plant_dose_an.py`, `plant_sweep_an.py`, `mech_analyze.py`), and the program that counts the sequences whose letters differ between the two searches, reads the shuffled controls and counts the cut sequences on the long line in each band. The shipped readers are unchanged.
  `run_reduced.sh` gains step 10e (Table 4's tilted sequences 7 to 24 regenerated beside 10a's six, since `plant_analyze.py` draws its controls from one random stream in job order; 69 sequences read both ways) and `run_full.sh` part C5 (all 204) and the band [2^-18, 1e-3] in part F (the 46 cut readings), each with a RED. References: `ref_plant_nofloor_reduced.txt` and `ref_plant_nofloor.txt` (new).
- `README.md`:
  - the note's title;
  - the classical start's numbers, which go up to 10^7 and are reproduced;
  - removed: the line on numbers of the classical start beyond the stored range. The note no longer prints numbers of the classical start beyond 10^7.
  - The map follows the note:
    - Section 5's row: the strength before a departure in the four sequences that stay; the doubling before the last; the 20 uncut sequences at 2^29; the factors of the small summands; 'towards 2^30 (24 reached it)'.
    - The curve's values move to the row of `grow_fates.py`.
    - The pair-counts row names `growth/t_p06.txt` line 34 for the 0.99.
    - Supplement S1's row names the third cut set's file and Figure S1's files and classes.
    - Figure 1's row names `weaktilt/ref_fig1_read.txt`.
    - Section 4's row gains:
      - the files that hold the heights;
      - what the field `locked` of `plant/dose/res_L*.jsonl` is, against the first figure of Table 5.
    - The run bound's row: 218 further sets containing 1.
    - The whole reduced run: the run of 2026-12-06 on this package. The line it replaces said '132 PASS, 34 RED' for the run of 2026-12-04, whose log reads 129 PASS and 32 RED; that was a miscount.
    - Section 4.3 (b)'s row: the doubling on which the plus sign is read (the last one each run prints).
    - Section 5's row and supplement S1's row: the exact counts behind 'at most 1.03 per cent' and 'at most 0.12 per cent'.
    - The values corrected in the note are corrected here too, each where the row repeats them: 3.4e-5, 3.91e-3, 0.013, 0.86, 1.02, 300 evenly spaced terms, the floor 1e-3, and the 20 000 integers drawn.
- `supplement/`:
  - `note_supplement.tex` and `.pdf` of draft 30: the moved text with seven named corrections (the low band from 2^-18 in S1; 3.4e-5; four from the outside read).
  - `model_expansion_proof.md`: a dated addendum at its end quotes two readers' remarks on two steps, and a third remark of ours gives the value of g at M/2 that the first remark uses (0.0033010; the page printed g only at M). No number changes, and the reply's own lines are not edited.
  - `g_values.py` and `g_values.txt` (new, ours): g at given n by `canon_measure.py`'s own definition, as outward bounds; the six programs of the reply are unchanged.
  - `README.md`: 'read blind twice', the second read, and the new hash.
- 2026-12-06: `src/period_none.py` and `data/ref_period_none.txt` added (step 12 of `run_reduced.sh` and `run_full.sh`): grow2 rerun at ce = 11 ... 22 for the two sequences s0_p09b1 and s0_p09b2 of the rule none; the least period on the top window (4050 from 2022; 2561 from 25 309), its start, the shift checks, a RED, and the octave counts compared with `data/growth_a2/`; two REDs in the step (one stored octave count changed, one dumped term removed). No other program changed.
- 2026-12-06: `src/tilt_coeff.py` and `data/ref_tilt_coeff.tsv` added (step 13 of `run_reduced.sh` and `run_full.sh`): the Fourier coefficient of the initial set, divided by its size, at the frequency each of the 84 tilted sequences of `data/plant/` takes; the gate (the coefficient at theta0 against the stored bre / bmod) is an assert; the RED changes one stored bre. No other program changed.
- 2026-12-06: `src/tilt_profile.py` and `data/ref_tilt_profile.txt` added (step 14 of `run_reduced.sh` and `run_full.sh`): the exact sum of the coefficient of the weights 1 + a cos(2 pi theta0 n) on [1, 2000] over a grid of offsets from theta0, with its gate; the argument RED flips the sign of the tilt and must fail.
- 2026-12-06: `src/recount_1L.py` and `data/ref_recount_1L.txt` added (step 15 of `run_reduced.sh` and `run_full.sh`): the counts and distances of Sections 3 and 4 recounted from the stored outputs under the note's definition (within 1/L of theta0, strength above three times the largest control); the table program `plant_dose_table.py` is unchanged and keeps the first version's tolerance.
- 2026-12-06, third version: `src/fig_torus_views.py` and `figures/fig_torus_views.pdf` added. They draw the unnumbered figure of the section 'In plain words', an illustration that reads no data; it is not a step of `run_reduced.sh` or `run_full.sh`. `README.md`: its row. `README.md`, the row of Section 4.3 (a): the interval 1.398 to 1.400 e-3 is now given for the 15 recursions that follow the curve (tilted towards zero, and untilted), as `data/recfromsets/ref_rfs_report.md` reads. `README.md`, the row of Section 5: a note that `escape/anat/w_L8000_p0.9_b3.line.txt` refines a weaker side peak, and that the top frequency behind the note's 1.071 L is line 8 of `ref_escape_period.txt`.

## The recursion from the first terms (src/prefix_*, data/prefix/)

| file | change |
|---|---|
| `prefix_model.c` <- `model_set.c` | Two basis kinds added in `make_basis`, seven lines in all (the diff is `+7 -0`, no line of `model_set.c` changed): `u:a:b:K` generates the first K terms of U(a, b) by the rule in memory (the span L is the K-th term; `u:a:b:K:r` drops the r-th term, 0-based, for the RED only) and `q:L:K:seed` draws K distinct integers of [1, L] with the generator's own state set to `seed*7919+12345`. The recursion, the octave sums and the dump of p(n) windows are untouched. |
| `prefix_roster.py` | New. Runs the lines of a roster with `./prefix_model` and reads each run with the reader of `rfs_read_sets.py` / `rline_read_rec.py` (the same definitions; the curve is read from `data/closure/out26.txt`). Writes one JSON line per run. An optional fourth argument replaces every `ce` (the reduced run uses 23). |
| `prefix_gate.py` | New. The prefix generator against an independent O(N^2) recursion; the first terms of U(1, 2); the RED (one prefix element moved). |
| `prefix_compare.py`, `prefix_tables.py` | New. The first compares a reading with the stored one at every height it holds; the second prints the stored readings as tables. |
| `data/prefix/read.jsonl` | The 54 stored readings. Substitution: in two rows (`known_tilt701`, `RED_tilt701_flip`) an absolute path inside the `basis` field (`f:2000:<folder>/work/tilt701.basis`) is replaced by `f:2000:work/tilt701.basis`. These two rows (a tilted set from Section 4, written by `plant_grow`) are stored for reference and are not in the roster. |
| `data/prefix/roster.txt` | The 52 runs of the other rows, `name basis ce line`, one per line. A run added later is a new line. |
| `data/prefix/gate.txt` | Output of `prefix_gate.py`. |


## 2026-12-07, the roster's second red
- The roster's RED_prefix_U12_K1000_drop500 dropped the 501st term (5687). That changes nothing the run reads: its reading equals U12_K1000's to every stored digit, so it was a red that could not fire. The master checked this (by a rerun of the two readings), and our own run agrees.
- It is replaced by RED_prefix_U12_K1000_drop2, which drops the second term (basis u:1:2:1000:1). Its reading at 2^22 is density 0.051 and line 0.36297, against 0.0685 and 0.40926 for the full first thousand terms. It was computed by prefix_roster.py from this folder, in 23 s.
- 2026-12-07: seven runs added to the roster, U12_K3 … U12_K9 (the first 3 to 9 terms of U(1,2)). All are on the curve (density 0.00141 and ratio 0.7211 at 2^22, the same as the run from {1,2}). They source the note's 'on the curve for every K ≤ 13' together with the readings of K = 10 … 13 stored above. They were computed by prefix_roster.py from this folder.

## 2026-12-07, Section 8: Wunderlich's 1971 recursion in his own setting
One group of programs was added (README, section 'Section 8 and Section S4'). Its file names carry the prefix `wunderlich_`; `seating_compare.py`, a comparison of stored tables, serves its step. Each program is a copy of the program that produced the numbers, with the changes below and no others.
- Paths became environment variables. `ULAM_BIN` (the folder of the compiled programs `wunderlich_wrec`, `wunderlich_arith`, `prefix_model`), `ULAM_WORK` (the output folder `wunderlich/`), `DR` (the data folder, read by `wunderlich_engine_check.py`). Their defaults are the settings of the stored runs.
- `wunderlich_engine_check.py` reads the stored curve of the start {1, 2} from `data/closure/out26.txt` of this package (the same file). `wunderlich_reader.py`, `wunderlich_bridge.py`: output folder `$ULAM_WORK/wunderlich`; the bridge runs `prefix_model` of this package (the same source as the program of the bridge's original run). The comparison programs `wunderlich_compare.py` and `seating_compare.py` are new; they only compare.
- Results of the original runs that this package does not reproduce: the page images from which Table I of 1971 was read.
- Four other groups were prepared for a draft of Section 8 and left this version before release, with the text they served; they are not in this package.
- Two edits to the earlier part of the package, made so that the package contains no internal item names. The docstring of `nested_period.py` says 'short stretches' in place of a word that the leak check of this package matches. The reference file `data/ref_u57_figs_sha256.txt` writes each hash in groups of five digits (the same hash; step 4b's comparison puts the hash that `shasum` prints in the same groups first). Two sentences of the 2026-12-07 entries above no longer name internal files.
