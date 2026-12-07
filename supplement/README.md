# Supplement: the expansion of the 1971 random model from the start p(1) = p(2) = 1 (computer-assisted, read blind twice; nothing in the note depends on it)

The recursion is p(n) = φ(λ(n)), λ(n) = Σ_{1 ≤ k < n/2} p(k) p(n − k), φ(z) = z e^(−z), from the start p(1) = p(2) = 1 (the 'canonical seed (1,2) recursion' of `programs/canon_enclose.py`). Everything below is for this start only. The result depends on the start, and nothing is claimed for any other.

The caveats of the first independent read, verbatim (blind_read/READ.md, section (e) and "Beyond the displayed theorem"):

- **Computed, not proved**:
  - the enclosure of p_1 … p_{10^6};
  - the aggregate sums over it;
  - the tail_intervals boxes on 13.8125 ≤ x ≤ 250000;
  - for the sharper bound only, the signs d_i > 0.
- **Assumed**: correctness of FLINT/Arb ball arithmetic and of python-flint 0.9.0; the standard Gauss–Legendre remainder.
- **Expansion to any fixed order: GAP.** This is a sketch. The triangular rule for the P_r, the "sufficiently late true prefix" M′ with its mixed term, and the x^J-weighted beta exponent are asserted, not carried out. The displayed theorem does not need it.

## How the proof was read

One separate model session (Claude Opus), which had not written the text, read Section 1 step by step and reran the programs, all but the enclosure beyond n = 10^5 (rerun separately; see below). As a check on the reading itself, it was given a copy with ONE error planted on purpose: the sign of κ in the definition of C₀ was changed to C₀ = B + μ − κ. The reader found it. The proof's own text, as shipped here, has C₀ = B + μ + κ and needs no correction. Where the read says 'FALSE as printed' or 'with the C_0 correction', it refers to that planted error; three editorial notes in the read mark the places.

A second separate model session (Claude Opus), on 4 December 2026, read another copy with one different error planted, in the stability step (the contact constant .26 changed to .20 and the contact display's bound .258 to .198). It marked exactly that inequality false from the copy alone, and every other step it checked holds; it reran the stored first million values and the five tail ranges. It noted one harmless slip in the x^-2 algebra, a (1 + B)^2 that should read (1 + B)^3; the page is not edited, and the reader's words are quoted in the addendum at its end. It read the expansion to any fixed order as a sketch and did not check it. Its audit of the programs follows: item (i) in our words, items (ii) and (iii) verbatim.

**(i) Where a float or a rounded number enters** (in our words). The two core programs (`canon_enclose`, `canon_measure`) use no floats. In `tail_intervals` and `canon_sharp`, `float()` serves only to report the maximum and to choose box widths; whether a box is accepted is decided in Arb. Some numbers are entered directly from the proof, not computed by a program: the 1e-7 head-and-cut-off-tail bound, the 0.001 shift, and the constants .455 and .0000081. The reader checked .455 and .0000081 against their sources: .45404 and 7.91e-6. No Arb program computes any of the stability-step constants: they are decimals written in the proof, and the reader checked them with 50-digit mpmath, which is not interval arithmetic.

> **(ii) Coverage of [13.8125, ∞).**
> - The runs cover [13.8125, 18], [18, 40], [40, 128], [128, 5000] and [5000, 250000]. Each box starts where the last one ended, a box that fails raises an error rather than being skipped, and 13.8125 is below log(10⁶ + 1).
> - Beyond 250000 the program computes nothing: that interval rests on the proof's analytic bound.
> - **No log of these runs was shipped with the program;** my reruns are the only reproduction.
>
> **(iii) The Gauss–Legendre error formula.**
> - The formula's constant is correct, and the code applies it correctly.
> - **The program does not check the formula's hypotheses** (the integrand is analytic on the unit disks and bounded by V there); they are argued only on paper.
> - I checked the paper inequalities at the stated threshold of 6.6. The smallest shifted real part is 6.6249, a thin margin of .025.
> - On sampled points the integrand reaches at most 2e-5 of V.

Its report is not included.

## What this folder holds

- `note_supplement.pdf`, with its source `note_supplement.tex` and its figure `fig2_run_cut.png` — the parts moved out of the note on 5 December 2026 to shorten it, verbatim except for the corrections of 6 December 2026 listed in `code/CHANGES.md`: Section S1 (the run cut with its table and figure, the bound for a run that does not begin at 1, and the proof of Proposition A.2), Section S2 (the closure of the 1971 model) and Section S3 (the tilt at ten further frequencies). References without the prefix S are to the note. The numbers in it were checked in the note before the move; `code/README.md` maps them to their programs.
- `model_expansion_proof.md` — Section 1 of a reply written by an AI system, verbatim (lines 16–155 of the reply; nothing inside them changed), with a dated addendum at its end (6 December 2026): two readers' remarks on two steps and one of ours (the value of g at M/2, from `g_values.py`), not part of the reply, which change no number. The reply states its own date and model:
  > Thu Dec 3 22:52:41 CET 2026
  > Written Thu Dec 3 23:11:31 CET 2026. Model GPT-6 (Codex).
  The rest of the reply (its other sections, which concern other questions) is not included. Where the text says "r27", it refers to an earlier round of the same dialogue, in which the expansion and the two bracketed 1% formulas were proposed with a numerical check; that round is not included.
- `programs/` — the six programs that Section 1 cites, as the model wrote them (unchanged). They need Python 3 and python-flint (version 0.9.0 was used); `canonical_audit.py` also needs NumPy.
- `g_values.py` and its output `g_values.txt` — ours (6 December 2026), not part of the reply: the kernel g of the proof page at given n, by `canon_measure.py`'s own definition (order 2, as in the page's command), printed as outward bounds. The addendum's third remark reads it.
- `canon/prefix1m.csv.gz` — the stored enclosure of p_1, …, p_{10^6} for the start p(1) = p(2) = 1: for each n the lower and upper endpoints of p_n in units of 2^-64.
- `rerun_2026-12-04/` — the logs of the rerun described below.
- `blind_read/READ.md` — the first independent read, by a separate model session (Claude Opus) that had not written the text, given a copy with one error planted on purpose; it found that error. Lightly edited for this release: internal file paths and session names removed, and editorial notes marking the planted error added. The edits are listed at the end of this file.

## Reproducing (run from this folder)

```
python3 programs/canon_enclose.py --limit 1000000 --bits 512 --out canon/prefix1m_rerun.csv.gz
gzip -dc canon/prefix1m_rerun.csv.gz | shasum -a 256   # must print the "decompressed" hash below
python3 programs/canon_measure.py canon/prefix1m.csv.gz --order 2 --target 1000001 --ends 16,2048,4096,10000,20000,50000,100000,200000,500000,1000000
for r in "13.8125 18" "18 40" "40 128" "128 5000" "5000 250000"; do python3 programs/tail_intervals.py $r; done
for r in "13.8125 18" "18 40" "40 128" "128 500000"; do python3 programs/canon_sharp.py $r; done
python3 programs/canon_one_percent.py
python3 programs/canonical_audit.py
python3 -B g_values.py 500000 500001 1000000   # must print g_values.txt
```

## Rerun of 2026-12-04 (`rerun_2026-12-04/`)

- `canon_enclose.py --limit 1000000 --bits 512` (python-flint 0.9.0): 112 s wall time and 1.73 GB resident memory on a laptop. Its output, decompressed, equals the stored `canon/prefix1m.csv.gz` byte for byte (the decompressed SHA-256 below); the two .gz files differ only in their gzip headers. A comparison with one digit changed fails, as it should. Its log (`enclose1m.log`) records the width at n = 10^6 as at most 2^-221, the figure the proof states before storage.
- `canon_measure.py` with the arguments above (8 s) reproduces every number of the proof's prefix table (`measure1m.log`).
- So a reader can regenerate the stored file in about two minutes; it is shipped anyway.

## Hashes (SHA-256)

- `model_expansion_proof.md` aa3972b948dae8583cfe530793723bdadac5812721047b783386d134f1ade9cb
- `blind_read/READ.md` 6ec06c81ee04f4a43f18fe36e045dc5e6f847350b0a436b7e5135f46367eb7d0
- `programs/canon_enclose.py` 2967e4730493c973d3049248b1695f4e54f2f5e30a9dbfe8dd1d582de9fed15a
- `programs/canon_measure.py` 706869b31ff2dce184b23bcb6d7d72b5760a1f424fcdc85e1de7699992eafed9
- `programs/canon_one_percent.py` 13a08ef957d53c87effcac97ab21198f0e13616780377df9055f5c904a5888a5
- `programs/canon_sharp.py` 7e284189651004439a3334be4406d711a4565222c41a491176c6d5a9b47155c3
- `programs/canonical_audit.py` ef54520f23bbc737a0e2fb7ebab61ecdf158a00c654d2ce0b33f08daa8312dfd
- `programs/tail_intervals.py` 72787f6b7bf2ebcd02adb77caafad4f8df0c625c6a2adea208cd36d85ef275f2
- `g_values.py` 702ed3d2cb902d89e3e04da84ad4deebae0d2040c7b1b8a5df70df622faddb68
- `g_values.txt` bffe2e87cee8680298c7ffe0639d57ea88215a287a0b2a2df59fbb9a368b4327
- `canon/prefix1m.csv.gz` bf11d22698814a1537f65e3a6fad29d71bcb8902bfbbc29bdcd9a43128037e5c
- `rerun_2026-12-04/enclose1m.log` 86cf1ae80a4568002095b730eb135fb45ca17bbc4bf8bcf6767186b76d3022fe
- `rerun_2026-12-04/measure1m.log` 1dd074ff232afa42d2127b35b86b5a66664bbf3bdeb29de0d4adbec6d353ce96
- `canon/prefix1m.csv.gz`, decompressed: 4feb9f9d2c5e3a92943457e4957d045e9e3a16e004b2412940fadc2fafefab6f

## Edits made to blind_read/READ.md for this release

- Title: an internal label of the reply removed.
- The lines "Reader", "Read", "Not opened" and "Reruns" rewritten without internal paths and names; what was read, withheld and rerun is unchanged in substance.
- Three bracketed editorial notes added ('Editorial note, not the reader's'), each marking the planted error: in the verdict, under (a), and in the heading of (e). Nothing else changed.
