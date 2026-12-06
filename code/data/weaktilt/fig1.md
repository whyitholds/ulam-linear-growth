## Part 2 — Figure 1 (no run): which curves level off

Figure: `fig1_dense_vs_1971.png`, sha256 8421631a…4b1 (the file of that date); the note's figure is b761b2ab…, as in `data/ref_grow_figs_sha256.txt`. Drawn by `src/grow_figs.py` from `data/growth_a2/`: SOLID = `s{1,2}_{p06b1,p06b2,p09b1,p09b2}.txt` (the sequences, drawn from j = 12 to their top), DASHED = `model_s{1,2}_*.txt` (the 1971 recursion from the same set, drawn to j = 22). Quantity: terms per integer on (2^j, 2^(j+1)], x = 2^(j+1). "Levels off" = the factor between consecutive doublings goes to 1.00 and stays there; "follows the curve" = the factor goes to about 0.72 (the decreasing curve). Numbers: `oct` lines of those files (script in `src/fig1_read.py`).

| panel | curve | line | top j | density at top | last factors | levels off? |
|---|---|---|---|---|---|---|
| (a) exactly-1 rule | p = 0.6, set 1 | solid (sequence) | 25 | 3.92e-3 | 1.003 1.001 1.001 1.000 1.000 | **YES** (flat from j = 18) |
| (a) | p = 0.6, set 2 | solid | 25 | 3.80e-4 | 0.728 0.726 0.723 0.713 0.723 | no, follows the curve |
| (a) | p = 0.9, set 1 | solid | 25 | 3.82e-4 | 0.796 0.753 0.723 0.719 0.717 | no, follows the curve |
| (a) | p = 0.9, set 2 | solid | 25 | 3.83e-4 | 0.801 0.743 0.725 0.717 0.721 | no, follows the curve |
| (a) | p = 0.6, set 1 | dashed (recursion) | 22 | 2.96e-3 | 0.847 0.968 1.012 1.003 | **YES** (from j = 20) |
| (a) | p = 0.6, set 2 | dashed | 22 | 1.01e-3 | 0.762 0.738 0.728 0.724 | no, factor still falling to 0.72 |
| (a) | p = 0.9, set 1 | dashed | 22 | 1.00e-3 | 0.762 0.738 0.728 | no, same |
| (a) | p = 0.9, set 2 | dashed | 22 | 1.00e-3 | 0.761 0.737 0.728 | no, same |
| (b) exactly-2 rule | p = 0.6, set 1 | solid | 24 | 5.30e-3 | 0.996 1.002 0.999 1.001 0.998 | **YES** (flat from j = 17) |
| (b) | p = 0.6, set 2 | solid | 25 | 4.53e-3 | 1.004 1.002 1.004 1.002 1.001 | **YES** (flat from j = 18) |
| (b) | p = 0.9, set 1 | solid | 25 | 4.14e-4 | 0.764 0.734 0.716 0.720 0.718 | no, follows the curve |
| (b) | p = 0.9, set 2 | solid | 25 | 4.13e-4 | 0.770 0.723 0.724 0.718 0.716 | no, follows the curve |
| (b) | p = 0.6, set 1 | dashed | 22 | 5.34e-3 | 1.007 1.004 1.000 1.002 | **YES** (flat from j = 19) |
| (b) | p = 0.6, set 2 | dashed | 22 | 1.10e-3 | 0.752 0.733 0.726 0.722 | no (**its solid sequence levels, 4.5e-3**: the one disagreeing pair) |
| (b) | p = 0.9, set 1 | dashed | 22 | 1.10e-3 | 0.792 0.752 0.733 0.725 | no |
| (b) | p = 0.9, set 2 | dashed | 22 | 1.10e-3 | 0.791 0.751 0.733 0.725 | no |

**For the caption:** of the eight solid curves THREE level off (panel a: p = 0.6 set 1; panel b: p = 0.6 sets 1 and 2); the other five fall by about 0.72 a doubling to the end. Of the eight dashed curves TWO level off (p = 0.6 set 1 in both panels); six fall, and by j = 22 their factor is 0.722-0.728 (still sliding down to 0.72, not levelling). Pairs in agreement: 7 of 8; the disagreement is panel (b), p = 0.6 set 2 (sequence levels, recursion falls). No p = 0.9 curve levels, solid or dashed. Limit: the dashed curves stop at j = 22 (the figure's own cut, `jmax = 22`; the stored recursions go no higher), so "does not level" for them means "has not levelled through j = 22 with the factor at 0.722-0.728". The sequences' own stored sets are the same as Table 3's (p = 0.6, 0.9, L = 2000, two draws).
