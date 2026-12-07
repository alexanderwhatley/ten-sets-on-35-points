# Certificates for the 35-point ten-set separation

Run the following command in this directory on Linux with Python 3.10 or later and GCC supporting C++20. The check uses the Python standard library and a C++ compiler. It requires no network connection.

```sh
python3 verify.py
```

The script checks the ten-set and triple witnesses, rebuilds the whole one-direction transfer, identifies its cyclic tight arcs, and checks all 24 determinant contradictions. Temporary files disappear on exit. Allow several minutes for the full graph and at least 1 GiB of available RAM. The full graph has 549,120,915 labeled arcs. The verifier streams these arcs, retaining only the tight ones in memory. The result uses exact integer tests throughout.

For a short run, use `python3 verify.py --quick`. This checks the integers, reversal word, chamber family and all local determinant contradictions using the 70 supplied recurrent arcs. The full run additionally establishes that these are exactly the recurrent tight arcs of the regenerated graph.

## Geometric and combinatorial witnesses

- `full10_straight35.json` contains 35 points with integer coordinates. The checker tests that every triple has nonzero determinant and counts the 110 oriented pairs with exactly nine other points on their exterior side.
- `small3_points.json` contains integer coordinates attaining the triple count `floor(11n/6)` for each size from 8 through 15 and for size 19. The same checker counts oriented pairs with exactly two other points on their exterior side.
- `explicit_wiring/ten_sets_wiring35.json` lists the 595 adjacent transpositions of one reversal word. The checker verifies that each swap creates an inversion and counts the union of the actual first and last ten-subsets visited. There are 55 swaps at position 10, 56 at position 25, and 111 distinct ten-sets.
- `full10_pseudo35.json` gives an additional certificate with a linear order and a strongly separated collection of 113 half-turn chambers. Their lower chambers and complementary upper chambers supply 111 distinct ten-subsets. The explicit word can be checked directly without a chamber completion theorem.

## Why the large step is needed

The manuscript sends every ordinary configuration on 35 sites to a 35-step closed walk in the physical-label transfer. The graph is derived in `physical_transfer.md`; the polar reduction and its geometric hypotheses are explained in the paper. Each arc has an integer reward equal to the number of pending exchanges ended at the newly scanned label.

`verify_graph.cpp` uses the original transition enumerator from `physical_compact.cpp`. It starts with the ten initial label insertions and visits every reachable state. At each labeled transition of reward e from u to v, it checks

```text
H(u) - H(v) - 35 e + 111 >= 0.
```

`potential.u16le.gz` is a gzip-compressed array of 4,204,379 little-endian unsigned 16-bit integers, indexed in deterministic order of first discovery. The certificate is merely a proposed potential until each inequality has been checked. Summing these inequalities on any 35-step closed walk gives a total reward of at most 111. A walk of reward 111 uses tight arcs everywhere.

The verifier topologically sorts the entire tight graph after removing one fixed anchor. This proves that every tight closed walk visits the anchor. Forward and backward reachability then recover precisely those arcs on tight closed walks. The wrapper compares the multiset of regenerated labeled arcs, including both action masks, with the determinant checker's input. Duplicate action labels would be counted separately. There are 60 recurrent states and 70 recurrent labeled arcs.

`verify_full10_upper.py` enumerates the 24 distinct 35-step returns to the anchor. For each return, it reconstructs which nine points lie on the exterior side of every marked chord. Transitivity of the angular order at each site implies further signs. The 18 signed Grassmann–Plücker comparisons in the data multiply to a strict inequality between identical positive products. Every candidate therefore fails straight realizability. Together with the integer example, this proves that 110 is the straight maximum; the reversal word gives a generalized lower bound of 111.

## Reconstructing the potential independently

The potential certificate makes a new optimization unnecessary. To reproduce its discovery, the original compact graph writer and maximum-cycle-mean program are included. The following optional commands use roughly 1.6 GB of temporary disk space in the current directory and require a POSIX system on a little-endian machine:

```sh
g++ -std=c++20 -O3 physical_compact.cpp -o make_graph
g++ -std=c++20 -O3 compact_mean.cpp -o find_potential
./make_graph 10 physical10
./find_potential 10 physical10 25 8 regenerated
```

The last command writes `regenerated_potential.bin` and an equality circuit. A valid upper potential need not be unique. The supplied verifier checks its inequalities directly, without relying on a claim about how it was found.

## Straight lines and pseudolines at levels four through twelve

The [companion to the rank 4–12 paper](levels-4-to-12/) contains the verification code, integer drawings, graph certificates, and replay instructions. To check the finite formulas for ranks 4–9 and the full-turn examples at ranks 4 and 12, run `cd levels-4-to-12 && python3 verify.py finite` from the repository root. The companion README lists the commands for the rank 10–12 gap proofs.

To recreate the certificate ZIP cited in the manuscript, run `python3 tools/package_levels_4_to_12.py` from the repository root. The script checks the SHA-256 digest of every input and of the finished archive.
