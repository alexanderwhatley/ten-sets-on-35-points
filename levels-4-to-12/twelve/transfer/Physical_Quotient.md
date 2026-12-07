# Exact quotients of physical cut states and scalar continuation dominance

The projection in this file preserves the actual event endpoint choices. It gives an independent explanation of the small graphs used for higher ranks. The full marked-path transfer and the meanings of gaps, pending arcs and gain bits G(i,j) are defined in ../stretchability/physical_transfer.md.

## The first row can be omitted

At an interior step adding a new physical label, its initial status is zero. It cannot be active anywhere in the first old gap, since it can enter only at a pending exchange after that gap. Consequently the first gap cannot split and no edge with source in gap zero can ever reject a move. In the successor update all of old gap zero stays within new gap zero. Differences confined to G(0,j) therefore influence only the new first row and disappear after projection. This applies also to right-boundary steps, since the new label still starts inactive. The final column is zero, as no processed label survives the final time slice at an interior cut. Process the initial k labels before applying this projection for exact finite counts.

In particular the scalar interior graph can start from the zero matrix and use any fixed prescription for the omitted first row, for example all zero or all one in its allowed entries. The all-zero interior matrix is genuinely reachable: the k initial sites can leave in nested order with no internal gain. Every reachable start with a richer matrix gives a subset of the continuations of zero, by monotonicity. Thus using this start gives the exact maximal asymptotic density, with terminal completion at cost bounded in k. The first-row-full construction of core_proof.md is useful for geometric circularization as well.

## Effective implications

A loop G(i,i) records a nonsplittable gap. A non-loop bit G(i,j) requires the next label to be absent in the earlier gap or present throughout the later gap whenever a 1-to-0 conflict would otherwise occur. Take the closure that allows composing true intervals [i,h],[h,j], or [i,h],[h+1,j]. Equivalently, if L_i and R_i are next-label statuses at the start and end of the old gap, add the logical implications

    R_i implies L_i,       R_i implies L_(i+1),       L_i implies R_j when G(i,j)=1.

The first implication holds because the next label can only depart in a gap. The second holds because at a pending boundary the next label can only enter. Adjoin every implied bit with L_i implying R_j, after discarding row zero when applicable. No nontrivial chain introduces a new diagonal: any diagonal was already set.

This closure preserves labeled legal moves and normalized successors. For admissibility, compose the implications on the old cells; no new illegal choice is introduced. In updating, a composition at the same gap can be routed through a single common fine cell of that gap. A diagonal gap with a genuine gain is unsplit. Across consecutive gaps, route the chain through the final fine cell before their mutual pending boundary and the first fine cell after it. Their new gap indices are equal if the old crossing acquires a physical endpoint, and consecutive if it stays pending. Thus every bit arising from an implied old edge is already implied by the bits arising from the original edges in the new state. Gains of the newly introduced label are common to both constructions. Monotonicity gives the reverse inclusion. Numerical checks on every labeled rank-seven and eight transition compare both choices and projected successors. On rank eight the adjacent-gap extension agrees bit for bit with ordinary positive-path transitive closure on the reachable projected matrices.

## Dominated successors for the scalar maximum

If G is a subset of H bitwise, every legal continuation starting at H can be matched at G, with precisely the same choices and score, and the two successor matrices remain ordered by inclusion. The closure is inclusion preserving as well. For any remaining length the best reward is therefore nonincreasing with the gain matrix. From any state discard an edge to H with gain r if another edge from that state reaches G⊆H with gain s≥r. Induction on the remaining number of physical labels proves that this scalar pruning is exact. Unlike the first-row and closure quotients this last deletion can lose individual nonmaximizing words.

For example, from the zero state the resulting rank-eight graph has 10,081 states and 237,472 distinct retained weighted edges; the rank-nine graph has 53,450 states and 1,839,781 edges. Integer superpotentials reproduce the complete values 43/15 and 160/53 on these much smaller graphs. A published source is required for the initial correspondence of ordinary reduced words with monotone weakly separated paths, not for a straight realization of an arbitrary path. See GGJNP [Proposition 2.3](https://arxiv.org/html/2204.03033v2).
