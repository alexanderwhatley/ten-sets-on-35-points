# Infinitely many finite rank-twelve gaps

## Statement

Write \(K^{\mathrm{lin}}_{12}(n)\) and \(K^{\mathrm{ps}}_{12}(n)\) for the maximum numbers of distinct full-direction twelve-sets on \(n\) ordinary and generalized planar sites, respectively. For every integer \(m\ge0\), putting \(n=109+41m\) gives
\[
 K^{\mathrm{lin}}_{12}(n)\le371+140m
 <372+140m=K^{\mathrm{ps}}_{12}(n).
\]
This progression gives a guaranteed difference of at least one set at each of these sizes. The accompanying manuscript proves a positive limiting difference at rank twelve by a separate zero-cost argument.

The proof uses the previously established closed-walk upper bound, the certified rank-twelve pseudoline density \(140/41\), and the nine-unit graph and local geometric certificates archived in *Near-extremal periods at rank twelve and a rank-dilation inequality*. The companion checker reruns every new finite check below. It also reruns the earlier size-109 checks. The earlier archive gives instructions for generating the quotient graph and verifies its integer potential on all 1,922,222,022 weighted transitions.

## Excluding a floor-achieving straight configuration

Let \(R\) be the reward of a closed walk on \(n\) physical labels and \(D=140n-41R\). With the certified potential \(H\), the reduced cost of an arc of reward \(w\) from \(u\) to \(v\) is \(H(u)-H(v)+140-41w\). These are nonnegative integers with total \(D\). The full-direction upper bound represents any relevant geometric configuration by a closed walk on \(n\) physical labels and bounds its reward by \(\lfloor 140n/41\rfloor\). For \(n=109+41m\), reaching that floor would require \(D=8\).

All arcs of any such walk occur in the previously supplied recurrent nine-unit graph. It has 568,961 vertices and 1,190,246 labeled arcs. Its zero-cost graph has two cyclic strongly connected components of 47 vertices each. Call them the critical components.

Remove their vertices and retain only arcs costing at most eight. The checker builds an integer potential \(J\) satisfying
\[
 J(u)\ \ge\ 1-18\,\mathrm{cost}(u,v)+J(v)
\]
on all 1,127,678 remaining arcs of cost at most eight. The bundled checker also verifies the same inequality on all 1,189,592 off-critical arcs through cost nine. Summation gives \(n\le18D\) on closed walks avoiding the critical components. Thus a cost-eight closed walk with \(n\ge150\) must visit a critical component.

For each critical component take one vertex \(r\), and compute shortest nonnegative costs \(d(r,u)\) and \(d(v,r)\) through budget eight. Retain precisely those arcs \(u\to v\) for which
\[
 d(r,u)+\mathrm{cost}(u,v)+d(v,r)\le8.
\]
The resulting two graphs have respectively 256 and 248 labeled arcs. If a cost-eight closed walk visits a vertex of the component, zero-cost paths allow one to reach that vertex from \(r\) and return to \(r\). Every arc of the original walk is therefore in this retained graph.

The earlier size-109 proof gave 29 explicit action words, of length at most 20, each geometrically impossible in an angular chart of span less than \(\pi\). Each word forces a signed rank-three bracket contradiction. The supplied geometric verifier checks those implications directly. For every configuration here a center can be chosen strictly inside every hull after deletion of 19 sites. Indeed every triple of such hulls shares the full-dimensional hull of at least \(n-57\ge52\) sites in general position. Helly's theorem for their open interiors supplies a common interior point. Take the center away from all site-pair lines. Each open semicircle then contains at least 20 sites, so every cyclic block of at most 20 sites spans less than \(\pi\). The projective angular chart of the earlier proof therefore excludes the forbidden words at every position, including across the chosen origin.

Track the longest suffix which is a proper prefix of some forbidden word and discard transitions that complete a forbidden word. The two products with the retained excursion graphs have 424 and 319 reachable states when seeded at all vertices with empty suffix. Any cyclically avoiding walk has its periodic product history among the reachable states, since the history depends on at most 19 letters. From every product state the checker searches the pairs (state, accumulated cost), with costs from zero through eight. No state in either graph can return to itself with accumulated cost exactly eight. This rules out straight attainment of the floor at all \(109+41m\ge150\).

The supplied earlier size-109 check exhausts all possible roots of a cost-eight, length-109 return. Its 333 candidate vertices induce 413 labeled arcs. The same geometric filter rules out every return with the required cost and length in its 662-state product. This proves the straight upper bound also for \(m=0\).

## Generalized constructions for all sizes in the progression

There are two affine paths of twelve-subsets of the integer line. The short path starts at \(I=\{0,\ldots,11\}\) and ends at \(I+41\) after 140 exchanges. The long one goes from \(I\) to \(I+109\) in 372 exchanges. The terminal state of each tile is the initial state of the next tile and is omitted from its stored half-open list. The tiles reuse the previous generalized paths with new starting cuts, respectively the zero-based chamber indices 67 and 61.

The verifier checks that every exchange replaces an outgoing label by a larger incoming label, that every short-tile state has diameter at most 19, and every long-tile one diameter at most 20. For each tile internally and for all four possible ordered tile junctions it checks the directed separation condition
\[
  \max(A\setminus B)<\min(B\setminus A)
\]
whenever \(A\) precedes \(B\). States from a tile of length \(t\) have support in \([0,t+11]\) in its own translated coordinates. Any nonconsecutive tiles are separated by at least 41 intervening labels, so their supports are disjoint and ordered. Hence arbitrary concatenations of these two tiles produce a monotone directed strongly separated affine path.

For \(m\ge1\), concatenate one 109-tile and \(m\) 41-tiles and repeat the resulting superperiod of length \(n\). It has \(372+140m\) distinct states before translation by \(n\). Cut at the initial block \(I\) and at the junction \(I+109\). The distances around the circle between the starts of the two cut blocks are 109 and \(41m\), so the two blocks are separated on both sides by more than the maximum state diameter 20.

Here are details of wrapping this affine path onto a single generalized configuration. Write \(J_0=I\), \(J_1=I+109\), \(d=109\), and reduce all labels modulo \(n\). States on the forward half from \(J_0\) to \(J_1\) lie in \([0,d+11]\); those on the backward half from \(J_1\) to \(J_0+n\) lie in \([d,n+11]\). Take a finite affine segment containing both halves and the preceding translated backward half. Its strongly separated sets occur in a common wiring by the strong-separation chamber theorem. Within that wiring the prescribed twelve-sets occur in the displayed order: the sum of labels increases strictly at every rank-twelve exchange in a reduced sweep.

Choose the order of the circular labels by placing, in sequence, the labels of \(J_0\) in bottom-to-top vertical order at the first cut, the forward middle labels in increasing order, the backward middle labels in decreasing order, and the labels of \(J_1\) in reverse bottom-to-top order at the second cut. In this order the forward sets and the complements of the backward sets are pairwise strongly separated. For two forward sets, exclusive labels in different blocks inherit their physical comparison. Inside a cut block an earlier-only and a later-only label exchange vertical order between the respective states; their orders before and after the crossing give exactly the chosen order at the relevant cut. The argument in reverse gives the same property for two backward complements, using the translated backward half at \(J_0\).

For a forward set \(S\) and backward set \(T\), the exclusive parts of \(S,T^c\) are \(S\cap T\) and the labels absent from both. Any shared labels lie in exactly one of the two cut blocks, since no state can span both. If an absent label also belongs to that block, each shared label lies below it on both sides of the corresponding cut, hence at the cut, since two wires cross at most once. At \(J_0\) use the preceding translated backward half to compare in a single affine wiring. All labels outside the shared block are on the same side of it in the chosen order. This proves the required cross-comparison.

The strong-separation chamber theorem now supplies one finite wiring realizing every forward set as a prefix and every backward set as a suffix. Thus its full turn contains all the specified twelve-sets. Reduction modulo \(n\) identifies none of the states within the half-open period: each state has diameter at most 20 and hence a unique circular gap longer than \(n/2\). Equal reductions could differ only by a translate by \(jn\); the integer sums of states strictly increase to exactly the initial sum plus \(12n\) on one full period. This verifies the lower bound \(372+140m\). For \(m=0\) the separately supplied reversal on 109 wires directly has 372 twelve-sets. The closed-walk upper bound agrees for every \(m\).

## Verification

Run `sh check.sh` in this directory with Python 3, gzip and a C++20 compiler. The new work is in `verify_family_graph.cpp`, `verify_family.py`, and `compatible_periods.json`. The supplied nine-unit graph and earlier finite certificates are reused as certified inputs. To regenerate that graph from the full transfer, use the earlier *Rank 12 Certificates* archive.

For chamber extension of strongly separated finite set systems see V. I. Danilov, A. V. Karzanov and G. A. Koshevoy, *Separated set-systems and their geometric models*, Russian Mathematical Surveys 65 (2010), Theorem 2.11 on extension to a rhombus tiling and section 3.1 on its strict wiring. For monotone weak separation and reduced-word sweeps, see C. Gaetz, Y. Gao, P. Jiradilok, G. Nenashev and A. Postnikov, *Repeatable patterns and the maximum multiplicity of a generator in a reduced word*, Proposition 2.3.
