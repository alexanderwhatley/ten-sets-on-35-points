# Exact finite one-sided levels at ranks 8, 9 and 10

Let \(M_k(n)\) maximize the number of adjacent exchanges across position \(k\) in a reduced word for the reversal of \(n\) wires. A straight geometric realization with \(n\) points \((x_i,y_i)\), ordered by increasing \(x_i\), counts the pairs whose line has exactly \(k-1\) points strictly below it and passes through no other point. Each such pair exchanges at rank \(k\) in the affine sweep. Write \(S_k(n)\) for the maximum in this straight-line class. Pseudoline upper bounds apply to \(S_k(n)\).

## Exact formulas

At rank 8, define

\[
F_8(n)=\lfloor43n/15\rfloor-15+\mathbf1_{n\bmod15\in\{1,2,8,9,10\}}.
\]

For \(n\ge8\), subtract from \(F_8\) the quantity in the corresponding row. All omitted sizes have zero correction.

| Correction | Sizes |
|---:|---|
| 8 | 8 |
| 4 | 16 |
| 3 | 9 |
| 2 | 10, 15, 17 |
| 1 | 12, 14, 18, 22, 23, 24, 25, 31, 32, 39, 40, 47, 54, 55, 70 |

At rank 9, put \(F_9(n)=\lfloor(160n+39)/53\rfloor-18\). For \(n\ge9\), the corrections subtracted from it are as follows.

| Correction | Sizes |
|---:|---|
| 9 | 9 |
| 4 | 18 |
| 3 | 10, 19 |
| 2 | 17, 20 |
| 1 | 11, 12, 14, 15, 16, 21, 22, 23, 25, 26, 27, 28, 29, 30, 31, 34, 35, 36, 68, 69, 70, 71, 74, 122, 123, 124, 176 |

The scalar rank-nine recurrence \(M_9(n+53)=M_9(n)+160\) holds for every \(n\ge177\). This is the smallest such threshold because it fails at n=176. Every value at this rank is attained by straight lines, as independently checked in `rank9_geometry/verify_rank9.py`.

At rank 10, put

\[
F_{10}(n)=\lfloor111n/35\rfloor-21+
\mathbf1_{n\bmod35\in\{2,5,10,11,15,16,17,21,22,23,26,27,28,29,32,34\}}.
\]

For \(n\ge20\), subtract 4 at 20, subtract 3 at 21 and subtract 1 at 22, 23, 26, 27, 28, 30, 32, 37, 63 and 67. All other values equal \(F_{10}(n)\). The values for \(10\le n\le19\), in order, are \(0,10,15,19,23,26,30,33,35,37\).

## Proof and reproduction

The physical left-to-right transfer is proved in `../stretchability/physical_transfer.md`. Process the first k labels with the initialization flag, then \(n-2k\) interior labels, then the last k labels with the termination flag. For \(n<2k\), initialization and termination can occur at the same label according to its membership in the first and last k positions. Equivalently \(M_k(n)=M_{n-k}(n)\) by reversing the vertical coordinate.

Each physical interior cut has a finite integer mask \(G\). Let \(U_m(G)\) be the maximum suffix score with m interior labels remaining, including the right terminal cap. The recursion takes the maximum of \(w+U_{m-1}(G')\) over the outgoing transitions in the physical graph. Its additive homogeneity shows that equality of **all** coordinates of two successive normalized layers separated by p positions gives a permanent common shift after p more labels. The implementation normalizes by the finite optimum and compares full coordinate arrays after screening with a hash. The exact full-vector identities, with layer indices given as total n, are

| k | Earlier layer | Later layer | Score increment |
|---:|---:|---:|---:|
| 8 | 142 | 157 | 43 |
| 9 | 225 | 278 | 160 |
| 10 | 104 | 139 | 111 |

Independent terminal boundary methods give the same initial right layer at all 99,355 rank-eight states and all 634,710 rank-nine states. The direct method completes terminal transitions sequentially. The reflected prefix method maximizes over disjoint cut masks as proved in `physical_cap_gluing.md`. Rank 10 uses the reflected prefix solver on 4,204,379 states. For rank 8, an ordinary simple generalized-wiring transfer on \((8!)^2\) states independently obtains the same scalar finite table and a full-vector shift from 156 to 171. The raw scalar values and equality checks appear in `physical_8.log`, `physical_9.log`, `physical_10.log` and `inplace_8.log`.

With C++20 and OpenMP, reproduce the rank-eight and rank-nine computations by compiling `../stretchability/physical_transfer.cpp` and `physical_finite.cpp`, then running e.g. `physical_transfer graph 9 graph9.bin` and `physical_finite 9 280 18 graph9.bin prefixes9.json 2`. The augmented complete matrix file is generated automatically next to the labeled arc file. For rank ten compile `../c4upper/physical_compact.cpp` and `physical_projected.cpp` (the latter links `-lzstd`), then run `physical_compact 10 graph10` and `physical_projected 10 150 20 20 graph10 target10.json 2`.

At ranks 9 and 10, the fixed labeled density cycle has optimal finite boundary histories in every residue, as verified by `physical_cycle_caps.cpp` and `physical_compact_cycle_caps.cpp`. These combinatorial statements concern allowable pseudolines. Geometry requires explicit realizations. The rank-eight straight all-n certificates live in `../higher_lower/`; the rank-nine straight coordinates and their standalone verifier live in `rank9_geometry/`. Three-point determinant tests and a growing-core extension establish the straight input for each verified size.

## Rank 11

For \(n\ge22\), set

\[
 F_{11}(n)=\left\lfloor89n/27\right\rfloor-23+
 \mathbf1_{\{3\}}(n\bmod27)-\mathbf1_{\{17\}}(n\bmod27).
\]

The values of \(M_{11}(n)\) are \(F_{11}(n)\) except for the following corrections, which are subtracted.

| Correction | Sizes |
|---:|---|
| 5 | 22 |
| 2 | 23, 24 |
| 1 | 25, 27, 30, 31, 32, 33, 34, 35, 38, 41, 48, 51, 54, 61, 78, 81, 88 |

The smallest onset for the scalar recurrence with step 27 and gain 89 is 89. The values for \(11\le n\le21\), by rank reflection, are \(0,11,17,21,25,29,32,36,39,41,43\).

Finite continuations permit removal of the first row of the physical gain mask. An interior or terminal label is inactive before its first incident event. The unique starting time cell in the old gap 0 has this label inactive and maps to new gap 0. No other old gap maps back to a time preceding that starting cell. Consequently, changing an old first-row bit cannot change transition legality, which only rejects a gain with the new label active at the earlier cell and inactive later. Its effect on successor bits is confined to the next first row. The reflected terminal score compares only pairs of indices \(1\le i\le j\le k-1\), and is likewise independent of that row. The full left boundary is evaluated before making the quotient, retaining the best score for each projected mask.

The rank-eleven projected graph has 4,204,379 states and 461,446,849 distinct weighted arcs. The last left initialization produces 2,817,356 distinct projected masks. The finite backward integer layers at n=161 and n=188 differ by exactly 89 in all 4,204,379 coordinates. The independent rank-eight quotient test yields the same complete 142 scalar rows as the unprojected calculation, and the same full-vector difference from 142 to 157. Compile `finite_core.cpp` with C++20, OpenMP and `-lzstd`, then run `finite_core 11 200 core11 3`. Build the compressed input with `../dominance/core_graph.cpp`, whose usage and first-row-preservation proof are in `../dominance/core_proof.md`. The exact output is `physical_11.log`.
