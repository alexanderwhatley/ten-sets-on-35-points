# Compact certificate for the straight tenth-level upper density 307/97

The independent check generates the physical product directly from genuine finite initial conditions. It needs the 1,269,976-byte little-endian potential and the two universal 11-action words. It requires no precomputed physical graph, stationary graph, or arc table. On a little-endian machine with a C++20 compiler, from the `automaton` directory run

```sh
g++ -std=c++20 -O3 -march=native verify_lean_rank10.cpp -o verify_lean_rank10
./verify_lean_rank10 check rank10_short_words.txt lean_rank10_potential.bin
```

The source reuses `../c4upper/aho_mean.cpp` for the finite-word matcher and `../c4upper/physical_compact.cpp` for the physical transition recursion. It first enumerates the ten honest initialization columns. It then fills the removable first row in the gain matrix, sorts the resulting initial states, and adds the empty internal state. It generates every reachable product transition in a deterministic breadth-first order, rejects forbidden word completions and checks

\[
 H(u)\ \ge\ H(v)+97w(u,v)-307
\]

on every remaining labeled arc. The stored potential has one unsigned 16-bit entry per visited state. Both the production run and a separate clean replay report exactly

```
finite projected seeds 443535, product states 634988, labeled allowed arcs 80039421, potential range 0..754, all 307/97 inequalities checked
```

Deleting the first gain row preserves all finite continuation action choices. This is justified in `finite_high_rank_summary.md`. Every straight finite history avoids the two indicated words in its interior columns by the geometric 11-column obstruction in `../stretchability/rank10_short_words.json` and its independent verifier. Telescoping the inequalities bounds the asymptotic interior reward per column by 307/97. The two boundary caps have fixed size and contribute bounded score. An independent 97-column integer straight configuration achieves 307 switches, proving equality.

To reproduce the potential by restricting the earlier full-product integer potential, use the same executable with `transfer` in place of `check` and append the three paths `../c4upper_data/physical10.states`, `../c4upper/aho10_short_potential.bin`, and `../c4upper/aho10_short_extras.bin`. These three large files are unnecessary in check mode. The word text stores each `(ends, starts)` pair as `(ends << 16) | starts` and agrees entry-for-entry with `forbidden` in `rank10_short_words.json`.
