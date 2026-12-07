# A concrete finite gap between straight and pseudoline levels

At the tenth one-sided level of 85 lines, the pseudoline maximum is 249 and every straight arrangement has at most 248 switches. More generally, the straight maximum is strictly smaller than the pseudoline maximum at every n≥320.

Use the two forbidden 15-column words from [the rank-ten geometric certificate](../stretchability/rank10_separation.md). Each word forces an internal nonstretchable Ringel minor in any containing physical history, independent of any events incident to labels outside the 15-column interval. Any straight arrangement must therefore avoid both words.

Let \(U(n)\) maximize physical score when both words are forbidden in the \(n-20\) interior columns. Allow the first and last ten columns to be unrestricted. This enlargement preserves an upper bound for every straight input. The product of the physical graph with the prefix matcher has 4,206,008 reachable states and 388,823,127 weighted arcs. Start at a real optimal-prefix state with the empty matcher. The terminal score at \((G,h)\) is the same reflected-cap maximum \(T(G)\) as in the unfiltered transfer. The finite backward recurrence now uses product arcs.

The comparison at n=85 gives \(U(85)=248\) and \(M_{10}(85)=249\). The filtered and unfiltered scalar maxima agree at every n from 20 through 84. Agreement of these upper bounds alone does not prove a straight lower configuration. Lower examples are certified separately by integer point coordinates.

The complete finite envelope has a short expression. Set

\[
F(n)=\left\lfloor\frac{19n}{6}\right\rfloor-20-
\mathbf1_{\{0,6,18,24,25\}}(n\bmod30).
\]

For \(n\ge20\), one has \(U(n)=F(n)\) except that the following corrections must be subtracted.

| Correction | Sizes |
|---:|---|
| 5 | 20 |
| 3 | 21 |
| 1 | 22, 23, 26, 27, 28, 30, 31, 32, 33, 37, 38, 39, 42, 43, 44, 49, 63, 67, 68, 73, 74, 79, 103, 104, 109 |

The full integer vectors at 160 and 190 differ everywhere by 95. The raw finite table through 190 proves the displayed expression, which holds without corrections beginning at 110. The sign of the scalar gap then reduces to a check on 210 residues. For n≥110 the difference \(M_{10}(n)-U(n)\) increases by one when n increases by 210. The last n where the difference vanishes is 319. The first sizes excluded by this filter are 85, 96, 104 and 107.

Compile `finite_aho.cpp` with C++20, OpenMP and `-lzstd`. Run `finite_aho graph10 ../c4upper/rank10_ringel_words.txt 210 2` with the rank-ten compact graph prefix. The complete finite output is `finite_aho10.log`. The geometry and data determining the forbidden words can be checked independently with `../stretchability/rank10_separation_verify.py`.

## Stronger finite envelope from the two 11-column exclusions

Replacing the two 15-column exclusions by the two universally forbidden 11-column words gives a stronger envelope \(V(n)\), with the same genuine initial and reflected terminal boundaries. Their local obstruction has a standalone check in `../stretchability/rank10_short_verify.py`. The stationary integer upper is certified on only 634,988 product states in `lean_rank10_certificate.md`. The straight periodic construction has 307 switches on 97 labels, so the straight asymptotic density equals \(307/97\).

For \(n\ge201\), the complete finite word-avoidance upper is

\[
 V(n)=\lfloor307n/97\rfloor-20+
 \mathbf1_{\{5,6,12,18,30,35,42,48,60,72,90\}}(n\bmod97).
\]

At smaller \(n\ge20\), subtract the following corrections from this expression. The absence of a size in the table means zero correction.

| Correction | Sizes |
|---:|---|
| 5 | 20 |
| 3 | 21 |
| 2 | 30 |
| 1 | 22, 23, 25, 26, 27, 28, 31, 32, 33, 35, 37, 38, 39, 42, 43, 44, 48, 49, 55, 60, 63, 67, 68, 73, 74, 79, 85, 90, 103, 104, 109, 115, 140, 145, 170, 200 |

The full integer layers at 233 and 330 differ uniformly by 307. This propagates indefinitely, and the finite table gives 201 as the smallest onset for this scalar recurrence. Crossing the least common period 3395 increases the difference \(M_{10}(n)-V(n)\) by \(97\cdot111-35\cdot307=22\). The last equality between the two envelopes occurs at 284. Consequently the straight and pseudoline maxima differ at every \(n\ge285\).

Integer point configurations independently realize every unrestricted maximum at \(n\le84\), and give 248 switches at n=85. Thus 85 is the first n at rank ten for which the two models differ, with the exact pair \(S_{10}(85)=248\), \(M_{10}(85)=249\).

`finite10_short_final.log` contains every scalar value through the full 233/330 comparison. `finite_checkpoint.cpp` computes these rows on the first-row-projected graph and verifies equality of the complete normalized vectors. Its restart cache stores each normalized integer row losslessly. Point witnesses and integer checks for individual straight lines reside in `../higher_lower/`.
