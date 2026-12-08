# The summand torus and two growth regimes of Ulam-type sequences

Andrei Shostka. First version 4 December 2026; second version 6 December 2026; third and fourth versions 7 December 2026; fifth version 8 December 2026.

## What is in this repository

- **`growth.pdf`: the note, 24 pages.**
  - Its source is `growth.tex` and the six figure files beside it.
  - The comments of the working source are removed. The PDF built from either source is the same byte for byte.
- **`pages_plain.pdf`: the question and the answer of the note in two pages of plain language.**
  - Its source is `pages_plain.tex`.
  - Its section and figure numbers are the note's.
- **`code/`: the programs behind the computations, tables and figures of the note.**
  - It also holds the stored outputs from which the note's numbers are read, and the commands that reproduce them.
  - `code/run_reduced.sh` reproduces from scratch at least one row of every computed table and figure. It compares each result with the stored output.
  - `code/run_full.sh` runs the full computations, which take hours.
  - `code/README.md` maps each statement of the note to its program, command and stored output, with the measured times.
- **`supplement/`: the computer-assisted proof of the expansion of Wunderlich's 1971 random model, from the start p(1) = p(2) = 1 (Section 3 of the note).**
  - Nothing in the note depends on it.
  - Its README says what is computed, what is assumed and how the proof was read.
  - The folder also holds `note_supplement.pdf`, with its source `note_supplement.tex` and its one figure. These are parts moved out of the note to shorten it, verbatim:
    - Section S1: the run cut, a run that does not begin at 1, and the proof of Proposition 10.2, which was A.2 before the fifth version.
    - Section S2: the closure of the model.
    - Section S3: the tilt at ten further frequencies.
    - Section S4, new in the fourth version: the computations behind Section 8 of the note.
- **`interactive/index.html`: an interactive page.**
  - It draws a sequence of Ulam's rule from an initial set {a, b} of your choice, or from one of the sets in its menu, up to 12 000.
  - It shows the phase of each term at a frequency of your choice.
  - It runs in a browser and needs no installation.
  - It opens at <https://whyitholds.github.io/ulam-linear-growth/interactive/>

## Other copies

- Zenodo, deposited 8 December 2026: DOI [10.5281/zenodo.24985500](https://doi.org/10.5281/zenodo.24985500) (the fifth version; every version: [10.5281/zenodo.24922938](https://doi.org/10.5281/zenodo.24922938)). Its `growth.pdf` and `note_supplement.pdf` are byte-identical to the files here. The fourth version, DOI [10.5281/zenodo.24953632](https://doi.org/10.5281/zenodo.24953632), is the record before it.

## How this note was checked

The note's section 'How this note was made, and the use of AI tools' says that models did the checking, and that its record is here. Before the fifth version that section was called 'Use of AI tools'.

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

### 7 December 2026: the third version

On 6 December a third version was made. It adds a section 'In plain words' after the abstract, and a plainer abstract. The section has one new figure, which draws the summand torus as a square and as a ring. No new result was added.

- **An outside reader checked the second version.** OpenAI's GPT-6 read the frozen second version. Its copy held one planted error, and it found that error.
  - On the true text, 85 of the 134 statements it marked hold and three are false. Twelve are wider than their source, twelve are unclear and twenty-one are unsupported, most of them citations whose sources were not in its copy.
  - Section 1.3 no longer says that all the other sequences keep a positive density. It now excepts two that left the curve and were still slowing at the largest height computed.
  - Section 5 and Table 8 now say 'before their departure' of the two sequences that were never within 3 per cent of the curve.
  - Its other findings were checked one by one. Some led to narrower wording. For the rest, the support was in the package, or in a cited work that its copy did not hold.
- **A cold read of the new text.** A fresh model reader read the new section and the opening pages and marked where it lost the thread. The section was rewritten after that read.
- **Checks of the changes.** A script checked every number of the new texts against the package. Then a fresh model reader read the changed text blind. Its copy held one planted error, and it found that error. Its other findings are corrected:
  - The section said that no pair of the sequence from 1 and 2 has both numbers in the middle third. That holds for the pairs drawn in Figure 4, not for the whole sequence: below a million, eight terms have their pair inside the square. The section now says so, and a recount by a new program reproduces the eight. None of the eight is among the terms Figure 4 draws, so its caption stands.
  - Three sentences now carry the scope of the computation again.
  - Wunderlich's estimate of about 250 terms up to 5000 is cited at pages 253 to 254, where its sentence runs.
- **A last blind read.** A fresh model reader then checked every sentence changed after that read. Its copy held one planted error, and it found that error. The wording it questioned was fixed, and three works it found missing from the list of what we read were added.
- **One sentence narrowed after that read.** Section 4.2 said that with a tilt of strength 0.10 or less no sequence takes the chosen frequency 'at any length'. Table 5 has three lengths, and the sentence now says 'at any of the three lengths'. It was not read blind again.
- **A new program.** `code/src/fig_torus_views.py` draws the new figure. It reads no data.

### 7 December 2026: the fourth version

The fourth version, made on 7 December, is a small update. It adds Section 8, 'The first terms'. There Wunderlich's 1971 recursion is started from the first terms of U(1, 2) themselves and from random sets of the same size. It is then compared with the sequences that the rule grows from those sets. The computations are in the new Section S4 of the supplement.

- **What the new section says.**
  - From the 26 terms of U(1, 2) below 100, the recursion levels off, with its frequency 1.2 × 10⁻⁵ from the sequence's.
  - From 49 of 60 random sets of 26 numbers, it decreases.
  - From all 120 random sets of 20 or 26 numbers, the rule's sequences grow linearly, as far as computed.
  - So the recursion does not explain that growth, and the note does not claim that it does.
- **Shortened before release.** The new section first grew to seven pages. On the author's decision it was cut to about one page, and the parts that were cut are not in this version.
- **Reads of the new section.** Every reader below got a copy with one deliberately planted error, to test the read.
  - The first fresh language-model reader missed its planted error, so its read does not count as a check of the numbers. The other problems it found were fixed in the text.
  - Five later reads found their planted error: four by fresh language-model readers and one by an outside language model, OpenAI's GPT-6. Each problem they found was either fixed or led to a narrower wording.
  - After the cut, a fresh language-model reader read every changed place, and found its planted error. Two mechanical checks then compared each later change with the wording that had been approved.
  - One question from these reads was tested directly. The recursion was started right past the largest number of each random set, as the sequences are. It decreased or levelled off as before in 119 of the 120 sets, and the section says so.
- **Corrections of the third version.** The outside model's read also found errors in text that stood in the third version. A separate reader, whose copy held two planted errors, checked each point and found both errors. None of the corrections changes a result.
  - Section S3 of the supplement said that none of sixty sequences is eventually periodic with a period up to 65 536. This was tested on the last doubling computed only, and the sentence now says so.
  - Section 6 used a statement on U(2, v) without stating its hypothesis, that v > 3 is odd.
  - Section 3 said that the other sequences keep a positive density. Two of them were still slowing at the largest height computed, and the sentence now names these two exceptions.
  - In Table 1, a diagonal of the torus can carry several integers at a rational frequency, so the row now speaks of one representation of n. The row of the strips now says 'with exactly one outlier' in place of 'with an outlier'.
  - The identity of Section 7.1 holds on ranges above the initial set. The printed counts are unaffected.
  - Gibbs (2015) first stated the middle third in words and named the outliers. He is now cited beside Steinerberger, and beside Gibbs and McCranie.
  - The OEIS sequences A060470 to A060472 are defined by 's or fewer' representations. From {1, 2} they give the same terms as the rule 'between 1 and s', as far as we checked. Appendix A and the section on the use of AI tools now say so.
- **New programs.** `code/` gains the programs of Section 8 and Section S4, with their stored outputs and steps 16 and 20 of `code/run_reduced.sh`. The programs of the text that was cut before release are not in this package.

### 8 December 2026: the fifth version

The fifth version, made on 8 December, is the final version of this note. It rewrites the front and the ending of the text. No result, proof, table or number of the fourth version changed, apart from the seven corrections listed below.

- **What changed in the text.**
  - The abstract is rewritten in shorter sentences.
  - Section 1 is rebuilt. The block 'In plain words' of the third and fourth versions is gone, and Section 1 itself now says what it said. Its picture of the torus now stands in Section 2. Its three parts are the rule and the question, the results, and prior work.
  - The ending is rebuilt.
    - The appendix on runs is now Section 10, and its propositions are 10.1 and 10.2.
    - Section 11 lists what is proved and what is computed.
    - Section 12 is a conclusion. It has four conclusions, four open questions and a closing paragraph.
  - The section on the use of AI tools is rewritten. It is now called 'How this note was made, and the use of AI tools'.
  - The supplement changes only where it refers to the sections of the note.
  - `pages_plain.pdf` is new.
- **Seven corrections of the fourth version.** Each is one sentence or one clause, and none changes a result.
  - The abstract and Section 1 now say 'at the heights computed'. Section 1 says that the model, 'in our runs, also levels off'.
  - After equation (1.1), the two uses of the letter s are told apart.
  - Section 4.1 says how the arc of the tilt, opposite zero, relates to the middle third of the lemma.
  - Section 4.4 says that the factor kappa varies with n and is taken as a constant.
  - The caption of Table 7 names the band in which the strongest frequency is read. Section 5 names the window in which the strength of a frequency is read.
  - Section 8 says what 'decreases' means there.
  - Section 9 said 'keeps growing'. It now says 'is still growing at the heights computed'.
- **How this version was checked.**
  - A script compared the fifth version with the fourth. Every theorem, lemma, proposition, proof and table is the same byte for byte, except where one of the corrections or the new numbering touches it.
  - The four open questions keep their statements word for word, and each gains a plain lead.
  - So the blind reads of the earlier versions, recorded above, still stand for the proofs.
  - Language-model readers checked the new text against the record of the work in twenty-two rounds, fifteen of them by fresh readers. The first round read the whole new text sentence by sentence. Each later round read the sentences that had changed, and named the exact file that it read.
  - Other fresh language-model readers read the front of the note and the two pages cold, without that record. An outside language model, OpenAI's GPT-6, did so twice.
  - One more fresh reader read only the abstract, Section 1 and the last two sections, as a reader in a hurry would.
  - The author read and approved the abstract, the introduction, the conclusion and the section on how the note was made.
- **What was not done for this version.**
  - No read of the fifth version carried a planted error. The note's own section on how it was made limits its planted reads to the earlier versions.
  - No reader of the whole text read the new conclusion or the new section on how the note was made. No outside model read them either.

## Reproducing the PDF

Run this command in this folder, with Tectonic 0.17.0:

    SOURCE_DATE_EPOCH=1796342400 tectonic -X compile growth.tex

- It reproduces `growth.pdf` byte for byte.
- The same command with `note_supplement.tex`, run in `supplement/`, reproduces `note_supplement.pdf`.
- The same command with `pages_plain.tex` reproduces `pages_plain.pdf`.

The first version, of 4 December, is the commit e4a098c of this repository. The second version is the commit 36d3daf, the third version is the commit be3b46f, and the fourth version is the commit 894569e. These are the sha256 hashes of the released files of the fifth version:

    2128471c7c1fd84a30ffa1bdcafaaa3c0694cbd2e0140f1d9f0e2fb64ac5db4d  growth.tex
    debdb0b464700254737c880c7ea4ae1637d122e9b4fe10a93c84d783f47426f7  growth.pdf
    8f1aadb30d2432fde8c2fd8f8d34a6ba60ffe2817913cc0db1fa61412c8e6e3b  supplement/note_supplement.tex
    4b6e44abf6b7fa017ed6f7e9d741cb5ebb99266f5e23db9c7b14d5f9b52f66eb  supplement/note_supplement.pdf
    d7f447622a2233522f9dc0e59e159f48dbf02edd8565ef5094001ce74e87b95b  pages_plain.tex
    db6034d474fa945c9f9075245467bba86421d326bb71d496c4d3d6878aa4dcc1  pages_plain.pdf
