# Blind read of §1 (asymptotics of the 1971 random-model recursion), 2026-12-04

Reader: a separate model session (Claude Opus) that had not written the text. Input: a copy of the reply's head and §1, with one error planted on purpose [see the note at (a)].
Read: the page; the model's six programs shipped in programs/; and further notes and logs of the model's working folder, which are not shipped here.
Not opened: the files the reader was told not to open (among them the full reply and the earlier round of the dialogue), and the project's own working notes.
Reruns: of copies of the shipped programs, byte-identical to them. The reader's own outputs (`out/`) and checks (`scripts/`, `red/`), cited below, are not shipped here.

## Verdict

**PROVED with corrections.** The displayed theorem holds for the actual recursion. It needs one correction, a sign typo in the printed definition of C_0. [Editorial note, not the reader's: that one correction is the planted error (see (a)); the reply as shipped here has the right sign and needs no correction.] It rests on computer-assisted steps. Every one of them that I could rerun reproduces its numbers exactly. The exception is the million-site enclosure beyond n = 10^5, which I was told not to rerun. The proof assumes no monotonicity or regular variation of p_n. All monotonicity and convexity used is that of the comparison profile g.

## (a) Comparison profile and constants: HOLDS after one FALSE line is corrected

- **FALSE as printed: `C_0 = B + μ − κ`. Correct: `C_0 = B + μ + κ`** (= B − 2log2 + π²/8).
  - [Editorial note, not the reader's: this was the PLANTED error. In the copy given to the reader the sign of κ had been changed on purpose; the reply as shipped here (model_expansion_proof.md) reads C_0 = B + μ + κ.]
  - Every later use needs +κ:
    - the order-y cancellation `−(μ−κ) − C_0 + B + 2μ = 0`, which reads 2κ ≠ 0 under the printed sign;
    - the page's own coefficient `πnp_n² = x + B + (B − 2log2 + π²/8)/x`;
    - the 1% constants `[.09 + .90/(2e) + …]`;
    - the shipped scripts (`q = x + b + (b + mu + kappa)/x`) and `canon/prefix_note.md` / `remote_lemma.md` (`U₀ = B + μ + κ`).
  - The mistake is a typo in one line. The structure is unaffected.
  - RED: `red/tail_intervals_red.py` is the shipped certificate with the printed sign. It fails at the first box, with residual 1.238 ≈ κ at x = 128 and 1.26 at x = 13.81 (`out/red_tail_*.log`).
- **Independent series check** (`scripts/series_check.py`): G(S) is expanded in y = 1/x with B symbolic and db/dx = y. The joint arcsine log-moments are computed from the Beta MGF's cumulants.
  - With +κ, the coefficients of y^0, y^1 and y^2 vanish identically in B. So the stated D (c = 1 − μ − κ, e = 2μ + κ + m₂/2 + 7ζ(3)/4) is right.
  - The page's d_2 = μ(1 − C_0) − m₂/2 − κ(2 − B) + c_3 matches the y² coefficient of 2λ − Q exactly, and the moment identities hold (E u = μ, E u² = m₂, E(u² − uv) = 4κ, E(u³ − u²v) = 8c_3).
  - Control: D + 0.1 breaks y² only. The printed −κ breaks y¹.
  - The y³ coefficient, B³/3 − 1.6526B² − 5.1885B + 26.8607, predicts the defect (x/2)·G = 1.748e-4 at x = 200 and 2.598e-5 at x = 1000. Measured: 1.759e-4 and 2.60e-5.
- **Sign and derivative claims HOLD**: Q', the bound P = B² − (2c+1)B + c − 2e, 0 < Q' < 1 + 2/x, Q' > 1 − 3.4/x² − 6/x³, Q'' ≥ −4/x², 0 < H' < .38, H'' > −.27, and (log g)' and (log g)''.
  - I re-derived these by hand (Q'' = −1/x² + (2C_0 − 3)/x³ + (P' − 3P)/x⁴) and grid-checked them (`out/constants_check.log`: H' ≤ .150, min 1 − H' + H'' = .84).
  - g is discretely log-convex across the geometric splice (ratios r, …, r, then nondecreasing). The real interpolation is not log-convex at t = 16. The page claims only the lattice property, and every continuous argument lives above 2048.

## (b) Certified prefix: HOLDS (algorithm); COMPUTED-AS-STATED (numbers)

- **Code review of `canon_enclose.py`**:
  - Every unordered pair i < j is counted exactly once. The smaller summand lies in a dyadic block [b, 2b) and the larger in an aligned block [t, t+b) with t ≥ b. On the same block the diagonal is removed and the sum halved.
  - Each pair is added when n = t + b − 1, and i + j ≥ n + 1, so the scheme is causal.
  - Lower and upper sums use the lower and upper endpoints (nonnegative). φ is taken at both endpoints, plus e^{-1} if 1 lies strictly inside, with floor and ceil outward and floor and ceil again at storage.
- **Rerun to 10^5** (`out/enclose100k.log`, 9 s): byte-equal to the first 10^5 rows of `prefix1m.csv.gz` and to the shipped `prefix100k.csv.gz`. Width at 10^5 is 2^-355.
  - The claim "width < 2^-221 at 10^6" is not logged anywhere and is not verified.
  - It is not needed: the stored width is ≤ 1 unit of 2^-64 at all 10^6 rows (audit log).
- **Independent float recursion** (`scripts/float_prefix_check.py`): agrees with the shipped midpoints to 1.27e-14 relative through n = 5·10^4. The arm (half the diagonal added) is off by 43% at n = 4. Through n = 10^6 (`out/float_prefix_1m.log`, 287 s): max relative difference 8.2e-14, so every stored million-site row is the right recursion to float accuracy. This is a consistency check, not a certificate.
- **`canon_measure.py` rerun** (8 s): reproduces the prefix_note table to all printed digits (`out/canon_measure.log`). Hence:
  - Σ_{≤M}|d| = 3.2063 < 3.21
  - Σ_{≤K} = 2.75226 < 2.753
  - Σ_{K<i≤M} = .45404 < .455
  - weighted sum .017954189778 < .01795419 (margin 2e-13)
  - sup (log i)|p/g − 1| = .000637 on (M/2, M] and .000963 on (2·10^5, M]
  - d_i > 0 on 2048 < i ≤ M (canon_sharp's assert passes).
- The extension of the weighted sum to every n > M (log n · g(n − i) decreasing in n) HOLDS.
- `canonical_audit.py` rerun: output byte-identical to the shipped `canonical-audit.log`. It covers the Decimal check to 1024, the 7 direct sums inside the tail enclosures, and the constants .140039 / 1.470687 / .257143. Its direct sums use float midpoints, so they are a check, not a certificate.
- **Logs**: the only shipped log for §1 is `canonical-audit.log`. The table lives in a note (`canon/prefix_note.md`). There are no logs for tail_intervals, canon_sharp or canon_one_percent. I reran all of them (below).

## (c) Tail defect bound (1): HOLDS; COMPUTED-AS-STATED

**Low mode (x < 128).** Re-derived:
- the arcsine fold: w = 1/(π cosh(z/2)), ℓ = log(n/(K+½) − 1), missing mass (x+B)·4arctan(e^{−ℓ/2})/π;
- d = 2·head + ∫(A − x − B)w − tail;
- the log identity (x/2){μ − d + 2log(1 + (B+d)/x) − log(Q/x)} = x·log(φ/g);
- the rationalised √(Q_u Q_v).
The lattice error is in fact ≤ g(K)g(n−K)/2 for either parity, so the coded term is generous.

**High mode (x ≥ 128).**
- Z = ∫_0^100 x[A − x − B − (u+v)/2]w gives s = x + B + μ + Z/x.
- The omitted pieces are < 1e-7 for x ≤ 10^6: I recomputed about 1.2e-9 at x = 10^6.
- The high-mode res formula equals (x/2)G.

**Quadrature.**
- The 10-point Gauss–Legendre remainder with a Cauchy bound on unit disks is l^{21}V/[21·C(20,10)²] per panel; the code sums Σ l^{21} ≤ 2^-20·length. HOLDS.
- The disk bounds HOLD on a grid (`out/disk_check.log`): |B|/Y ≤ .46, |C_0/y| ≤ .44, |D/y²| ≤ .05, Re Q ≥ 9.7, |cosh(z/2)| ≥ cos .5, |Im u| ≤ 1.
- The integrand is ≤ 1.1x² + 26x, well under V = 20(x+10)².

**Reruns.** All five ranges reproduce exactly (`out/tail_*.log`, ≤ 10 s each):

| range of x | boxes | bound |
|---|---:|---:|
| 13.8125–18 | 1671 | .021996 |
| 18–40 | 472 | .021970 |
| 40–128 | 704 | .018843 |
| 128–5000 | 669 | .009612 |
| 5000–250000 | 729 | .007836 |

**Independent quadrature** (`scripts/indep_defect.py`, my own g, head and integral). At x = 14.5, 16, 20, 30, 60, 100, 127.9, 200 and 1000 the value lies inside the shipped enclosure every time (`out/indep_defect.log`).

**Remote x ≥ 250000 HOLDS**, with slack:
- cut at √n;
- quadratic expectation Q + μQ' + m₂Q''/2 − κQ'²/Q;
- E|u|³ < 44 (43.4) and 60(|u|+|v|)³/x², hence 3520y²;
- the W bounds; the bound (3600 + 15B + 4B²)/(2x) = .0091 at x = 250000, which tends to 0.
The order-y cancellation in this step is the one that needs +κ.

**From h^(K) to h^(M) HOLDS**:
- the linear term .01795419;
- the remaining products need n ≤ 2M and have one parent above M/2 with |d| < 1.60e-7. Total 7.9e-6 < 8.1e-6, which also absorbs the excluded diagonal (≈ 1e-8 in the signed version).
- .021996 + .017954 + .0000081 = .039958 < .045.
- g_M = .002384 < .0024 and φ(8) = .002684. The central quarter gives λ ≥ 1.978, which excludes the small branch.

## (d) Stability: HOLDS, complete

- **Homotopy** p_n(t) = φ(λ_{p(t)}) − (1−t)r_n: it equals h at t = 0 by induction and is the true recursion at t = 1.
- **First contact** on a finite horizon is valid by continuity. λ_p cannot cross 8 before contact, because φ stays in g_n(1 ± .3052/m) < φ(8).
- **Secant**: a_n = φ(ξ)(1 − 1/ξ), ξ > 8, so a_n/g_n ∈ [.8556, 1.0222].
- **The equation v + Tv = F**: I re-derived it term by term:
  - mixed term over i ≤ M;
  - ordered convolution with the diagonal correction 1_{2|n}(h_{n/2}u_{n/2} + u²_{n/2}/2);
  - T_{nk} = g_{n−k}a_k with the *profile* g (g_1 ≈ .514), not p.
- **Inverse**: R = T − TR. The column induction gives R ≥ 0, using discrete log-convexity and r = .974 ≥ 1.024·g_1·g_M = .00126. Then R ≤ T. The unit-input row induction gives Σ_k R_{nk} ≤ 1 (g decreasing).
- **Norm bounds**, each re-derived by hand:
  - g² ≤ .413x/n (1.2942 < 1.2975);
  - excess ∫ = 4e^{m/2}e^b[1 − (1+b)e^{−b}], with exponents giving M^{-1/6}e^{−b/4}, total .14004, so S_n ≤ 1.4734;
  - beta bound π2^{1/m}/(1 − 1/m)·.413 = 1.4707;
  - log(2M)/log M = 1.0502.
- **Contact RHS** = .25714 < .258 < δ = .26.
- **Limsup step**: valid, because the fixed columns satisfy x_n R_{nk} → 0 and the row norm is ≤ 1.48. U ≤ 1.8704U² with U ≤ .26 forces U = 0, since U > 0 would need U ≥ .535.

## (e) Does §1 prove the stated expansion? Yes, with the C_0 correction [Editorial note, not the reader's: that one correction is the planted error (see (a)); the reply as shipped here has the right sign and needs no correction.]

- p/g = 1 + o(1/x), then the expansion of √(Q/x), then 2λ from the large-branch identity, and the partial sums by integration by parts (2√(NX/π)(1 + (log X + log π − 2)/(2X))). I checked all four steps.
- No monotonicity or regular variation of p is assumed.
- **Computed, not proved**:
  - the enclosure of p_1 … p_{10^6};
  - the aggregate sums over it;
  - the tail_intervals boxes on 13.8125 ≤ x ≤ 250000;
  - for the sharper bound only, the signs d_i > 0.
- **Assumed**: correctness of FLINT/Arb ball arithmetic and of python-flint 0.9.0; the standard Gauss–Legendre remainder.
- The complex-disk and remote-lemma constants are stated tersely. I checked them; they hold with margin.

## Beyond the displayed theorem, also in §1

- **|p_n/g_n − 1| < .025/log n for n > 10^6.** COMPUTED-AS-STATED: canon_sharp gives 3465 / 1467 / 1413 / 1572 boxes, maxima .0079996, .0079934, .0079998 and .0079829 (`out/sharp_*.log`). The margin to .008 is 2e-7, but each value is a rigorous box bound. The contact RHS is .02397 < .024. HOLDS.
- **1% thresholds 801 / 412 / 104467.** COMPUTED-AS-STATED: the last violations are 800, 411 and 104466, and the excess at 104466 is 1.1084e-9 (`out/one_percent.log`). The analytic extension past 10^6 HOLDS with +κ.
- **Extra coefficient πnp² = x + B + C_0/x + o(1/x).** HOLDS as a proof with non-explicit constants:
  - the x^-2 cancellation is confirmed by my series;
  - the x²-weighted absorption V ≤ C_ε + CεV is sound;
  - an explicit O(y³) version exists only in `canon/remote_lemma.md`, not on the page.
- **Expansion to any fixed order: GAP.** This is a sketch. The triangular rule for the P_r, the "sufficiently late true prefix" M′ with its mixed term, and the x^J-weighted beta exponent are asserted, not carried out. The displayed theorem does not need it.

## Unverified

- The million-site enclosure beyond n = 10^5 was not rerun (by the brief). Its stored rows are the input of canon_measure, canon_sharp and canon_one_percent. They agree with an independent float recursion to 8.2e-14 relative.
- The pre-storage width claim 2^-221 (no log).
- FLINT/Arb itself.

## What I derived that the record may not hold (mine, unread)

- The y³ coefficient of G for this profile is B³/3 − 1.6526B² − 5.1885B + 26.8607. So r_n/g_n = (that)/(2x³) + O(B⁴/x⁴): the leading defect is positive and of order B³/(6x³). It matches the measured defect at x = 200 and 1000 to 0.6% and 0.1%.
- Cheapest check: rerun `scripts/series_check.py`. Search done: none — I did not search the record (blind read).
