# Straight lines and pseudolines at levels four through twelve

## Verification material

This archive accompanies Alexander Whatley’s December 2026 manuscript. The paper designates the one-sided exchange maximum by \(F_k^X(n)\), the number of distinct full-direction sets by \(K_k^X(n)\), and the common limiting density within model \(X\) by \(c_k^X\). The two models are ordinary straight lines and reduced pseudoline wirings.

From the extracted directory run

~~~sh
python3 verify.py
~~~

The driver uses Python 3.10 or later, SymPy 1.14, a C++20 compiler, Zstandard development files, GMP with C++ headers, gzip, and a POSIX shell. The binary integer potentials supplied here are little-endian. The full replay was prepared on 64-bit Linux. The compiler must retain assertions. Temporary builds and generated graphs go into the system temporary directory.

| Command | What it checks |
| --- | --- |
| `python3 verify.py finite` | All 1,441 finite one-sided maxima in the required initial ranges for ranks 4–9, the equality of the complete upper-bound vectors after their periods, the finite straight geometric templates for every residue, and the full-turn examples at ranks 4 and 12. |
| `python3 verify.py periods` | Integer straight constructions in every rank covered by the paper, integer upper potentials at ranks 4–11, and the unrestricted high-rank periodic words. Negative integer values of each quadratic are counted on the entire infinite orbit. |
| `python3 verify.py geometry` | The two rank-ten and two rank-eleven word obstructions, rank-ten finite drawings, the drawing at rank eleven on 92 sites, and all 80,039,421 permitted rank-ten product actions. |
| `python3 verify.py eleven` | Fresh generation of the rank-eleven projected physical graph, construction of the two-word product, and all 463,326,747 weighted inequalities for the straight upper bound \(56/17\). |
| `python3 verify.py large-finite` | The geometric constructions and residue arithmetic giving the rank-ten straight finite formula from 857 onward. The checker links against GMP. |
| `python3 verify.py twelve-local` | The hand proof’s polynomial identities, the independent 523-sector sign check, the two sets of recurrent actions and their nineteen-step words, the two rank-twelve periods, and the finite full-direction progression starting at 109. |
| `python3 verify.py twelve-global` | Direct generation of all 9,679,697 implication classes. Tests every one of 3,284,270,669 labeled actions, finds 1,922,222,022 distinct weighted transitions, and recovers the two cyclic zero-cost components with all 106 labeled actions. |
| `python3 verify.py rebuild-layers` | Additional full finite recurrences for the unrestricted and filtered rank-ten and rank-eleven graphs. Builds 128-bit base keys for the boundary solver, processes genuine finite ends, saves each complete value layer, and compares scalar entries against the recorded tables. Allow extra time and several gigabytes of temporary disk space. |

Running without a section executes the first seven checks. The final row is available as an additional replay. The main finite theorem for ranks 4–9 can be checked with the `finite` section alone. For the rank-twelve limiting gap use `twelve-local` and `twelve-global`. The nine-unit extraction for the separate finite progression can also be reconstructed by using cutoff 9 in the global extraction procedure in `twelve/README.md`. The earlier scan transcript is `twelve/transfer/quotient_scan_nine.log`.

## How the certificates give the theorems

- In a physical transfer state a bit records the existence of a left-label gain between two chronological gaps. A labeled step records the ending and starting slots of exchanges at one new site. See `levels/stretchability/physical_transfer.md` and `twelve/transfer/Physical_Quotient.md`. The potential is an array of integer vertex values. The transition generator tests the potential difference on every permitted edge.
- `check_finite.cpp` reconstructs true boundary occupations, evaluates exact integer suffix scores and compares every state at total sizes 225 and \(225+d\). `check_tables.py` checks each finite maximum against the displayed formula. Integer point lists for the matching lower bounds are under `levels/c4lower`, `levels/higher_lower`, and `levels/automaton`.
- At ranks ten and eleven, the JSON files under `levels/stretchability` give site selections, local side data, the Grassmann–Plücker comparisons and their multiplicities. The text mask lists used in the product graphs encode each action as \(2^{16}E+S\). Appendix B of the manuscript gives the same lists in hexadecimal.
- At rank ten, the finite upper-bound formula is reached in all residues from size 201 on the filtered graph. Geometric coverage reaches every size from 857. In the auxiliary affine verifier the stored starting size 193 in residue 96 and its first translate 290 represent the same construction. The checker compares starting sizes at the first translate at least 201 and checks the corresponding gain of 307. It also verifies the unshifted construction.
- `check_rank12_global.cpp` builds the implication quotient directly. It retains the zero-cost edges for its strongly connected component calculation and regenerates all labeled actions in each cyclic component. Its two cyclic edge sets must agree exactly with `twelve/data/critical0.tsv` and `critical1.tsv`. The earlier generation by projection from the larger graph is available in `twelve/transfer`.
- For the finite rank-twelve progression, `twelve_progression/Rank_12_Progression.md` and `Mixed_Tiles.md` give the proofs corresponding to the scripts there. The earlier circular lifting lemma is in Alexander Whatley, *Straight lines and pseudolines give different maxima for planar ten-sets*, [Hexagon 2612.00237v1](https://hexagonmath.org/2612.00237v1). For the numerical drawing at size 51, `examples/51_sites.json` contains the integer coordinates.
- The input geometry allows unrestricted horizontal spacings. The straight densities at ranks eleven and twelve have distinct proved upper and lower bounds. The next fixed rank in the conjecture is thirteen.

`replay/` contains transcripts and scalar tables from preparation of this edition. SHA-256 checksums of the distributed files are in `SHA256SUMS`. On a Linux system they can be checked with

~~~sh
sha256sum -c SHA256SUMS
~~~
