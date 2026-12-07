# A second separation at rank eleven

Let \(S_{11}^{\rm line}(n)\) count the largest possible number of exchanges at the single lower level 11 of an arrangement of \(n\) straight lines. The limiting density for pseudolines equals \(89/27\). For ordinary straight lines,
\[
\limsup_{n\to\infty}S_{11}^{\rm line}(n)/n < 89/27 .
\]

The full rank-eleven physical transfer in `../c4upper/full11_check.log` checked its integer potential on all 28,718,943 states and 3,723,848,349 destination-reward transitions. Its recurrent zero-slack graph consists of two components of 33 states each, with 39 actual labeled transitions in each. The full transfer regenerated the letter masks of the recurrent transitions after computing the potential.

Each component forces its own 17-letter word. Nine local marked chords suffice to fix all 84 bracket signs on nine ordinary physical sites. A special direction at infinity is unnecessary here. The selection uses a projective chart to order the eight sites other than a distinguished physical site \(P\). The search chooses \(P\) leftmost and orders the rest by their slopes from \(P\). The projective change of coordinates
\[
 (x,y,1)\longmapsto\bigl(y-y_P,\,1,\,x-x_P\bigr)
\]
has positive determinant and sends \(P\) to \((0,1,0)\). For the other selected sites, division by \(x-x_P>0\) preserves all bracket signs. This reduces discovery to searching marked nine-element projective order types. Verification subsequently uses the nine original physical labels and needs no assumptions about chart coverage.

Both words are tested directly on an isolated block, starting with eleven pending exchanges of unknown outside origin. After the wholly local chords are determined, four-site signed divided differences force the selected physical signs. Eighteen strict inequalities in products of projective brackets telescope to an impossible identical product on both sides. The finite checker validates these integer-sign proofs in the same way as in `rank10_separation.md`.

The two critical components each have ten primitive returns of length 27 to a singleton phase. Building their word-avoidance product graphs verifies that a path avoiding both forbidden words has at most 42 consecutive steps within either component. Write \(N=28,718,943\). A full zero-slack run in an ordinary arrangement can visit each of the \(N-66\) outside states at most once and can enter each recurrent component at most once. With at most 43 vertices from each component, it has at most \(N+19\) edges. One unit of integer slack per \(N+20\) consecutive steps already gives
\[
\limsup_{n\to\infty}S_{11}^{\rm line}(n)/n
\le 89/27-1/[27(N+20)] .
\]
The full word-avoidance transfer subsequently checked the stronger bound \(c_{11}^{\mathrm{line}}\le 56/17\). Its maximizing combinatorial cycle has 168 exchanges on 51 labels, and the integer potential stabilized after 50 final Bellman passes. The computation is recorded in ../c4upper/aho11_ringel.log. Geometric attainability of this bound remains open.

Run the following command with `rank10_separation_verify.py` and `rank11_separation_certificate.json` beside the script.

```sh
python rank11_separation_verify.py
```

The small checker verifies the geometry and all possible walks in the supplied full-graph recurrent components. The external exhaustive computation is the input establishing that the two listed components exhaust all recurrent tight states and labeled edges.
