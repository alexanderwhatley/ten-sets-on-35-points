# A permanent rank-eleven separation from four finite rows

Let V_n be the ending dynamic-programming row for the two 17-action words which cannot occur on eleven-level straight lines. It has 4,213,964 integer entries. The index n includes the two eleven-label boundary caps. The same monotone transfer T sends V_n to V_(n+1), commutes with an additive constant, and commutes with entrywise maximum. Applying the fixed left boundary functional gives the filtered finite maximum U(n).

Direct comparison of the four supplied rows gives, in every coordinate,

    V_187 ≤ max(V_170+56, V_153+112, V_136+168).

The same inequality holds after applying any further number of transfers, then after evaluation of the left boundary. Repeatedly substitute the three earlier indices until a size between 136 and 186 is reached. Consequently for n≥187,

    U(n) ≤ (56n+b_(n mod 17))/17,
    b_r=max(17U(j)−56j : 136≤j≤186, j≡r mod 17).

The unfiltered pseudoline maximum M(n) on eleven-level sweeps satisfies the exact formula in ../finite_high_rank_summary.md. Its gain after 459 labels exceeds the gain of this upper by exactly one. The last equality allowed by the displayed upper is n=611. Thus S_11(n)<M_11(n) at every n≥612. At n=92 the separate exact point and finite-DP certificates give 279 and 280, respectively.

Run python3 verify.py with libzstd installed. The four compressed rows use byte differences from their optimal value, preserved in each header. To regenerate the genuine rows from the graph, compile ../finite_checkpoint.cpp in C++20 with OpenMP and Zstandard, generate the first-row-full graph as described in ../finite_high_rank_summary.md, then run the checkpoint program with rank 11, that graph's prefix, ../../c4upper/rank11_ringel_words.txt, a maximum of at least 187, the thread count and an empty checkpoint directory.
