# A finite full-turn bound for straight planar point sets

Let `K_k(P)` be the number of different k-element subsets of a planar n-point set that a straight line strictly separates from the other points. Let `c_k` be the limiting maximum multiplicity of the generator s_k per letter in reduced words for reversal. If n≥3k−1, then

\[
 K_k(P)\le \lfloor c_k n\rfloor .
\]

More generally the same inequality holds whenever there is an origin o for which the open halfplane on either side of every line through o contains at least k points. The proof constructs an infinite monotone weakly separated path of k-subsets with translation n and exactly one exchange for each distinct exposed k-set in a full circuit. The translation counts the original points. It does not charge twice for points visible from both sides of a half-turn.

## Center and angular coordinates

A sufficiently small generic perturbation preserves all existing strictly separable subsets, since there are finitely many. We may assume there are no three collinear points and no two parallel point-pair directions. Choose one representative normal from each open interval of constant projection ordering during a full turn. At each normal use the line THROUGH the kth point perpendicular to that normal. Its closed inner halfplane contains n−k+1 points and its boundary contains just the kth point. Any three closed inner halfplanes share at least n−3(k−1)≥2 original points. Across two common points the three boundary lines account for at most three incidences. Thus one of the common points lies on at most one boundary. A sufficiently short move there into that boundary's inner side, if needed, gives a point in all three open inner sides. By planar Helly the open inner sides of all these representative lines have a common point o. Choose it away from all point-pair lines. Each representative's kth projection from o is strictly positive. Refine the finite set of representatives beforehand so successive angles, including at the wrap, differ by less than a half-turn.

Write the polar coordinates around o as (r,φ). Every original point gives infinitely many lifted angles φ+2πj, all distinct. Number these angular copies consecutively in strictly increasing angular order. A full revolution increments each label by n.

At one of the chosen generic normal angles α, let A(α) contain the k points with largest projection along that normal. Choose h_α>0 strictly between the kth and (k+1)st projections. This is possible because the kth projection is positive. Choose the thresholds periodically. Each selected point satisfies r cos(φ−α)>h_α, so it has exactly one lift in the open interval I_α=(α−π/2,α+π/2). Use this lift to form a k-subset of integer labels, also written A(α).

## All pairs of states are separated

Fix α<β. For β−α≥π the two open windows are disjoint and all labels of the first precede all labels of the second. For 0<β−α<π their union has length less than 2π. No original point has two angular copies in the union. On their shared window the function

\[
 \phi\ \longmapsto\ \frac{\cos(\phi-\beta)}{\cos(\phi-\alpha)}
\]

increases strictly from 0 to infinity. Its derivative is sin(β−α)/cos²(φ−α). Below the unique angular value where the ratio equals h_β/h_α, the normalized projection along the first normal is larger. Above it the second is larger. Therefore each A(α)-only point in the overlap lies below the separating angle, and each A(β)-only point above it. Angles in the first window alone are all further left; angles in the second window alone are all further right. Thus every label lost between the two states is smaller than every label gained.

A generic full sweep changes one point at a time at its rank-k crossings. Across a sufficiently short interval surrounding a crossing the shared k−1 points keep their angular lifts. All successive exchanges are increasing, and the preceding argument establishes pairwise weak separation across arbitrarily many revolutions. An attained set of top points has a connected angular support, since its defining strict inequalities describe a nonempty proper convex cone of directions. Thus one circuit visits each separable k-set once.

In particular a single circuit gives a repeatable pattern in the sense of Gaetz–Gao–Jiradilok–Nenashev–Postnikov, with number of exchanges K_k(P) and shift n. Definition 3.5 and the following discussion in [their paper](https://arxiv.org/html/2204.03033v2) give c_k≥K_k(P)/n. For a direct endpoint convention, one can introduce k new smallest dummy labels at the start of a finite repeated path, replacing them one at a time by the starting set's labels in increasing order. The added states remain weakly separated from all later states because each inserted prefix lies below the remaining entries of the starting set. Proposition 2.3 then gives an ordinary reduced word, which extends to reversal. Applying this construction to t circuits and taking t→∞ gives the asserted inequality.

## The ordinary three-set case

The published density c_3=11/6 gives K_3(n)≤floor(11n/6) for n≥8. The ordinary weak-order dynamic program in `reduced_word_audit.cpp`, run with `8 3 both`, gives 14 for all pseudoline configurations at n=8, proving the same upper there. Ramos's Theorem 3.1(ii) supplies the matching geometric lower bound beyond the small sizes, with the listed exception n=19. Theorem 3.1(i) is the corresponding pseudoline lower bound. The accompanying integer straight configurations cover n=8,...,15 and 19; see `../c4lower/fullturn/small3_points.json` and `verify3.py`. Ramos established the earlier upper floor(11n/6)+1 for n≥10. See [The Number of Extreme Triples of a Planar Point Set](https://doi.org/10.1007/BF02711130). Together these statements settle the proposed exact ordinary planar count for n≥8. The small exact pseudoline upper values at n=4,5,6,7,8,9 are 4,7,12,12,14,16. For n=2k the center rank is counted twice because each dividing line contributes two oriented k-sets.

## A complementary half-turn overlap bound for pseudolines

For any ordinary or pseudoline half-turn, at most min(n,4k−2) wires ever visit both the top k and the bottom k positions. If label a visits the top k before the bottom k, at its first top visit at least a−k smaller labels are already below it. These pairs have crossed and can never return. A bottom visit leaves room below for at most k−1 such wires, so a≤2k−1. Reversing the order gives a≥n−2k+2 for the opposite timing. For n≥2k these are the only ways to visit both distinct ranges. For n≤2k the stated upper is immediate.

Equality is attainable. For n≥4k−2 take disjoint left and right initial blocks of size 2k−1. For 2k≤n<4k−2 use complementary block sizes in [k,2k−1]. In the left block of size m, successively bubble labels k+1,...,m into position k, yielding 1,...,k−1,m,m−1,...,k. Every label in that block has now visited the top k. Mirror the construction on the right. Move the entire left block to the bottom and the right block to the top by crossing blocks while preserving their internal orders. Positions k,...,m of the left block now lie in the global bottom k since m≤2k−1. Finishing the block reversals also takes labels 1,...,k to the bottom k. The right block works by reflection. All steps reverse pairs that have not yet crossed. For n≤2k all labels already visit both ranges in the initial and final orders. This improves the 2k² overlap bound used in the proof of Theorem 4.3 of the cited Gaetz et al. paper and applies to arrangements without straightness.
