# The summand torus and two growth regimes of Ulam-type sequences

Andrei Shostka. First version 4 December 2026; second version 6 December 2026.

## What is in this repository

- **`growth.pdf`: the note, 20 pages.**
  - Its source is `growth.tex` and the five figure files beside it.
  - The comments of the working source are removed. The PDF built from either source is the same byte for byte.
- **`code/`: the programs behind the computations, tables and figures of the note.**
  - It also holds the stored outputs from which the note's numbers are read, and the commands that reproduce them.
  - `code/run_reduced.sh` reproduces from scratch at least one row of every computed table and figure. It compares each result with the stored output.
  - `code/run_full.sh` runs the full computations, which take hours.
  - `code/README.md` maps each statement of the note to its program, command and stored output, with the measured times.
- **`supplement/`: the computer-assisted proof of the expansion of Wunderlich's 1971 random model, from the start p(1) = p(2) = 1 (Section 3 of the note).**
  - Nothing in the note depends on it.
  - Its README says what is computed, what is assumed and how the proof was read.
  - The folder also holds `note_supplement.pdf`, with its source `note_supplement.tex` and its one figure. These are parts moved out of the note to shorten it, verbatim:
    - Section S1: the run cut, a run that does not begin at 1, and the proof of Proposition A.2.
    - Section S2: the closure of the model.
    - Section S3: the tilt at ten further frequencies.
- **`interactive/index.html`: an interactive page.**
  - It draws a sequence of Ulam's rule from an initial set of your choice, on the circle at a frequency of your choice, with the phase of each term.
  - It runs in a browser and needs no installation.

## How this note was checked

The note's section 'Use of AI tools' says that models did the checking, and that its record is here.

### What the drafts said

Until the last drafts, that section described the checking as follows.
- The quotation is verbatim.
- Its references use the numbering of the released note and its supplement.
- The omitted part is the sentences on GPT-6, which the note keeps.

> Like the writing, the checking was done by models. Propositions A.1 and S1.1 (of the supplement; A.3 of the drafts) were read blind twice by fresh model readers given a copy with one planted error; the first missed it and its read was set aside; the second found it and read every statement as holding. The certificates of the rule with between one and s representations were checked by a program that reads only the certificates, and fails on each of five perturbations of every certificate. A fresh model reader then read the whole note blind, in a copy with one planted error, in the run bound; it found the planted error, and besides it four false statements (two slips of figures, one clause of a heuristic and one of wording), two gaps in the heuristic of Section 6, twenty-one sentences that claimed more than their tables showed, seven terms used without definition and four unsupported sentences; all were corrected by exact replacement, fifty-five changes in all. The proved case of Section 6 and the paragraph on where the patch touches the band were added after that read and were read separately, by another model reader, who found no error in them. [...] The proof in the supplement was read once, by a Claude model reader given a copy with one planted error, which the reader found.

### 4 December 2026

- **A blind read of the whole note.** A fresh model reader (Claude Fable) read the whole note once more, blind. Its copy held one planted error, in the proved case that opens Section 6.
  - The reader found the planted error, marked it false with counterexamples, and gave the true form.
  - It read the other nine proved statements as holding.
  - It found one real gap (a paragraph that needs an infinite sequence), seventeen sentences wider than their tables, five sentences with no status and eight contradictions between places.
  - It checked eighty-seven quotations by script. It reran the two headline experiments with its own generator, to 2^24, and checked Lemma 2.2 in exact rationals.
  - All its findings were corrected.
- **A second blind read.** Another fresh model reader read the corrected text. Its copy held one planted error, and it found that error.
  - It listed five contradictions between places, three gaps and five sentences wider than the body.
  - It read none of the note's proved statements as false.
  - All were corrected.
- **A claims run.** It checked every number new or changed in that corrected text against its source.
  - 63 were the same. 17 of them were numbers of unchanged sentences that the changes only re-set; they were taken from earlier checks without a rerun.
  - 6 were different, and all were corrected. For 2, no source was found.
  - After those corrections the changed numbers were checked once more: 22 the same (5 of them read at second hand), none different, and 3 with no source found.
  - Of those 3, two stand: a defined convention, and a reading of a quotation that the script checked. One sentence was softened.

### 5 December 2026

- **The counts of sequences that level off or leave the curve where the recursion does not.** These counts are in the introduction, in sentence (e) of Section 4.3 and in the summary table.
  - They were corrected to the note's own definitions. One caption and one sentence of Appendix A were reworded.
  - The corrected counts are eight of fifteen (five level off, and three leave the curve without levelling off), and six of six at L = 2000, a = 0.30.
  - A script checked them against the stored readings of those runs. The script was made to fail twice: once by a changed count in the text, and once by a changed reading in the data.
  - These changes were not read blind again.
- **A second blind read of the supplement's proof.** A fresh model reader read it. Its copy held one planted error, in the stability step.
  - The reader marked exactly that inequality false, from the copy alone. It found every other of the proof's eighteen steps holding.
  - It also listed three points of the audit of the certificate programs. `supplement/README.md` records them.
  - The general argument to every order is a sketch, and was not checked.
- **The programs.** `code/run_reduced.sh` and `code/run_full.sh` were run whole, from an empty folder, on the released code. Their results and times are in `code/README.md`.
- **A cold read by an outside model.** An outside model reader (OpenAI's GPT-6) read the frozen draft cold. Its copy held one planted error, and it found that error.
  - It marked 44 of the 78 statements it read. Direct tests found 31 of the marks real and 13 not.
  - A check of every number against the reference files of this repository changed three more places, and a reader of one proposition changed one.
  - All were corrected by exact replacement: 36 in the note and 7 in the supplement. Five printed reference lines were added to the programs' outputs.
  - A claims run then checked the corrected text. Of 59 changed numbers, 58 were the same, one was rounded outward and none differed. 23 bounds could be computed, and all held.

### 6 December 2026: the first version

- **A blind read of the changed sentences.** A fresh model reader read them blind against the package. Its copy held one planted error.
  - This read was set aside: its package still carried the note's source, so the planted error could be found by comparing files.
  - The three points it raised were corrected.
  - One of them was a figure rounded twice. So the 152 printed numbers whose reference line is itself rounded were recomputed from the raw counts:
    - 147 were the same.
    - That figure and one bound were corrected.
    - The two figures of one summary were given to the digits of the list beside them.
    - One bound that the stored precision could not decide was confirmed by an exact count from a stored list. Three more printed lines give those counts.
  - One further sentence was restricted to the doubling on which it had been read.
- **A second blind read, with no source.** A second fresh reader then found a new planted error from the raw counts, and one false clause beside it (on the gaps in the proved case of Section 6).
  - In remarks of its own it named two sentences on prior work that said slightly more than their sources.
  - These three were corrected by exact replacement. They were not read blind again.

### 6 December 2026: the second version

On 6 December a second version was made, after two more checks.

- **A cold read of the public text.** A fresh model reader (Claude Fable) read the first version. Its copy held one planted error, and it found that error. Its other findings are corrected in the second version:
  - A sequence now takes a frequency when its strongest frequency lies within 1/L of it. The measured distances are given.
  - Under this rule the tilt towards zero is followed by that frequency in one of forty-two sequences, not in none.
  - The range of the comparison with the recursion, two counts and the status of three periodic sequences are now exact.
  - The lemma that turns the certificates into a proof is printed (Lemma A.3).
  - Section 6 cites Finch's theorem on sequences with finitely many even terms.
- **New programs.** Four programs were added to the package, with their reference outputs. They are steps 12 to 15 of `code/run_reduced.sh`.
- **Checks of the changes.** A claims run checked every changed sentence against the package. Then a fresh model reader read the changed text blind. Its copy held one planted error, and it found that error.
- **Changes made after that read.** A claims pass checked them against the outputs of the package. They were not read blind again.
  - The median distance from θ0 at L = 500 in Section 4.2 is now 1.4·10⁻⁴. It was 1.0·10⁻⁴.
  - The last step of the six ratios to the recursion is given in full: four rise and two fall.
  - One sentence on the search from 2^-18 is restricted to the tables where it was checked.
  - One distance to other frequencies now names the window in which it was read.
  - The choice of the five pairs in Section 5 is now described from Table 3 itself.
  - Table 8 now names the folder that holds the proof of the expansion.
  - Section 4.1 had a sentence and a row of Table 8, written for this version, that counted the sign of the initial set's coefficient at the frequency each levelled sequence took. Both were removed before release. The same sign appears at those frequencies for the plain interval from 1 to 2000, and for most sequences that do not level off.
  - A sentence on the profile of the tilt itself was added in their place.

## Reproducing the PDF

Run this command in this folder, with Tectonic 0.17.0:

    SOURCE_DATE_EPOCH=1796342400 tectonic -X compile growth.tex

- It reproduces `growth.pdf` byte for byte.
- The same command with `note_supplement.tex`, run in `supplement/`, reproduces `note_supplement.pdf`.

The first version, of 4 December, is the commit e4a098c of this repository. These are the sha256 hashes of the released files of the second version:

    d56dde8774f332c46eba390dec3ba0d28d8c27264c48d45be318b59d8e13e8e7  growth.tex
    e6237b6a1817286475b74ba2827d574de945318158723c742fa693fcffe1f93a  growth.pdf
    008b8dc5db56cd751d909c5cf9fc2db9415f1c3cc0109e43e7dd87423701b8d1  supplement/note_supplement.tex
    300eb6cd908f848aa206c6bef61802e3a45123bb50b765a48a3d16398590f09f  supplement/note_supplement.pdf
