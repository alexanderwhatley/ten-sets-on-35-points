# Straight-line lower certificates from translated edge patterns

Let $S_k(n)$ count the maximum number of chords with exactly $k-1$ sites strictly below their line in an $n$-point set with distinct abscissae in general position. The rank-five witness gives $S_5(n)\geq (7/3)n-O(1)$. The upper bound uses a separate finite-state certificate.

## Coordinates

A witness stores the period $p$, horizontal increment $D>0$, increasing entries $X_0,\ldots,X_{p-1}<X_0+D$, offsets $B_0,\ldots,B_{p-1}$, and marked pairs $(i,j)$ with $0\leq i<p$, $i<j$. For integer $t=qp+r$ with $0\leq r<p$, put
$$
 x_t=qD+X_r,\qquad P_t=(x_t,x_t^2+B_r).
$$
Translation by $p$ changes all points by the same orientation-preserving affine map $(x,y)\mapsto(x+D,y+2Dx+D^2)$. It suffices to verify each marked pair once.

For a marked chord $(i,j)$ set $w=x_j-x_i$, $H=\max B_r-\min B_r$. At distance $u>0$ to the left of $x_i$ or right of $x_j$, the bare parabola lies $u(u+w)$ above its chord and the offsets can worsen this difference by at most $H(1+u/w)$. Thus a site outside the chord interval at any distance $u>H/w$ lies strictly above the chord. Test all sites up through the first outside this distance on each side using the signed integer
$$
 (x_j-x_i)(y_t-y_i)-(y_j-y_i)(x_t-x_i).
$$
Negative values count the sites below the chord. The zero tests for nonendpoints guarantee robustness under small perturbations of any finite truncation.

One period of `rank5_witness.json` has 18 sites and 42 marked chords with exactly four strictly lower sites each. All 42 pairs are distinct up to translations by 18. Their endpoints and lower sites have uniformly bounded distance from each marked pair's first index. In the segment $0,\ldots,n-1$, discard a fixed number of periods touching either end. Every remaining translate of each marked chord still has four lower sites and no additional points on its line. Perturbing this finite set slightly keeps every marked strict comparison and gives a general-position set. The count is $42\lfloor n/18\rfloor-O(1)$. The program `verify_witness.py` uses integer arithmetic only and gives 63 as the minimum absolute determinant among sampled rank-five comparisons.
