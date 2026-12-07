# Twelve-site determinant proof and fourteen-site obstruction

The proof is Appendix C of the manuscript. Run `python verify.py` from this directory to check the geometry and recurrent walks.

The companion’s top-level check_rank12_global.cpp also performs a direct scan of the full implication quotient and reconstructs the cyclic zero-cost actions. Run python3 verify.py twelve-global from the companion root.

## Data and transfer provenance

The coordinates, original marked order and critical components are certificates from earlier stages of the rank-twelve investigation. The directory data contains the 50-site problem, the deletion drawings, the two critical graphs and the earlier six-unit extraction. Its graph rows give source, destination, ending mask, starting mask, and cost. The two shorter critical files omit cost, which is zero on every row.

The directory transfer contains the original physical-transfer description, the quotient construction, the C++ generation and extraction sources, the integer potential, the earlier scan log, and the periodic lower-bound inputs. Each physical label closes the pending exchange slots indicated by the ending mask and inserts new pending exchanges in the indicated gaps. The local checker builds the actual ordered list of these events.

The full graph scan checked 1,922,222,022 weighted transitions on 9,679,697 states. The verifier in this archive checks the exact potential checksum, all 103,765 labeled actions in the recurrent six-unit extraction, and that contracting the two listed zero-cost components leaves an acyclic graph. The completeness of that extraction follows from the earlier full scan. Every zero-cost cycle survives the six-unit cyclic-component extraction. The included source and potential allow a new full scan.

## Optional reconstruction of the earlier global scan

These commands use a 64-bit little-endian Linux system, a C++20 compiler, OpenMP, and Zstandard headers and libraries. The intermediate transfer files span several gigabytes. The scan emits unordered rows. Sort both files before comparing their contents.

~~~sh
mkdir -p build
g++ -std=c++20 -O3 -fopenmp transfer/dominance/core_graph.cpp -lzstd -o build/core_graph
g++ -std=c++20 -O3 -fopenmp transfer/c4upper/project_core.cpp -lzstd -o build/project_core
g++ -std=c++20 -O3 -fopenmp -DQUOTIENT_KEYS transfer/c4upper/extract_slack.cpp -lzstd -o build/extract_slack
gzip -dc transfer/potential.bin.gz > build/potential.bin
build/core_graph 12 build/core12 30000000 1
build/project_core 12 build/core12 build/project12 16777216 10000
build/extract_slack 12 build/project12 build/potential.bin 140 41 build/extracted 4 6
LC_ALL=C sort build/extracted/tight_graph.tsv > build/regenerated.tsv
gzip -dc data/rank12_slack6.tsv.gz | LC_ALL=C sort > build/reference.tsv
cmp build/reference.tsv build/regenerated.tsv
~~~

The path interpretation of reduced words and the comparison of one-sided and full-direction densities are discussed in Gaetz, Gao, Jiradilok, Nenashev and Postnikov, *Repeatable patterns and the maximum multiplicity of a generator in a reduced word*. [arXiv:2204.03033](https://arxiv.org/abs/2204.03033)
