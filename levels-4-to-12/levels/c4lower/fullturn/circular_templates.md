# Exact all-direction constructions from circles with periodic radial perturbations

Write \(K_k(n)\) for the maximum number of strictly linearly separable \(k\)-sets among \(n\) planar points. Together with the polar upper bound, the integer templates prove

\[
 K_4(n)=\left\lfloor21n/10\right\rfloor\quad(n\ge11),\qquad
 K_5(n)=\left\lfloor7n/3\right\rfloor-\mathbf1_{3\mid n,\ 18\nmid n}\quad(n\ge14).
\]

The same certificate system, combined with the physical transfer upper bound in `physical_full_upper.md`, proves

| Rank | Exact number of straight full-direction sets | Range |
|---|---|---|
| 6 | \(\lfloor53n/21\rfloor-\mathbf1_{n\in\{23,25,46,67\}}\) | \(n\ge17\) |
| 7 | \(\lfloor19n/7\rfloor-\mathbf1_{n\bmod7\in\{3,6\}}\) | \(n\ge20\) |

For the second upper bound, the **same** polar pseudoline lift carries all ranks through five at once. On the exact joint pseudoline density polytope at ranks two and five, the exposed face with fifth-rank density \(7/3\) consists of the single pair \((7/18,7/3)\). Thus if a 5-set count equals \(7n/3\), then its 2-set count must be the integer \(7n/18\), requiring \(18\mid n\). The polytope's supporting inequalities are certified independently by the joint-rank automaton. The angular sweep uses exactly one transition per distinct full-turn strict \(j\)-set, since each such subset is exposed on a single open circular arc. Indeed its admissible directions form the nonempty intersection of the open hemispheres \(\{v:(x-y)\cdot v>0\}\), over its selected \(x\) and unselected \(y\), contained in any one of them and hence connected. This identifies both coordinates of the limiting lifted vector exactly.

## Certificates

Run `python verify_full.py 4 5 6 7`; its dependencies `ring_bounds.py`, `wrap_finite.py` and `verify3.py` use the Python standard library. Each requested rank uses the corresponding `fullK_certificates.json`. The verifier checks all sizes in each residue class until an integer bound proves the infinite tail. In rank four the longest finite interval stops before \(n=607\); in rank five the largest cutoff is 2425. Finite coordinate proposals may use `sin` and `cos` to choose integer points, but every finite conclusion is determined solely by integer orientation counts. Bounding each contiguous point block by an axis-aligned box prunes the determinant counts without relaxation; a skipped block is checked to be strictly on the asserted side. Every marked chord must contain only its two endpoints and have exactly \(k-1\) points on its marked side. These strict signs survive an arbitrarily small general-position perturbation. Each directed chord with \(k-1\) exterior points produces one full-turn rank swap, hence one exposed \(k\)-set.

## A finite defect in a periodic array

Each residue table specifies a finite defect of \(d\) indices, followed by copies of a period of \(p\) indices, including positive consecutive horizontal gaps, nonnegative integer biases \(b_i\), and a list of positive marked chord spans per anchor. For each \(n=d+hp\), these arrays also extend cyclically to the integers. Write \(x_i\) for the cumulative horizontal gaps, \(L=x_{i+n}-x_i\), \(A>0\) for the horizontal length of an ordinary \(p\)-point period, and \(B=\max_i b_i-\min_i b_i\). The biases have been translated so that \(\min_i b_i=0\). We place the actual points at

\[
 P_i=\frac{(\cos(\tau x_i),\sin(\tau x_i))}{1+\tau^2b_i/2},\qquad \tau=2\pi/L.
\]

For \(i<j\) a marked chord, set \(w=x_j-x_i>0\) and

\[
 W=3\bigl(\lceil|b_j-b_i|/w\rceil+\lceil\sqrt B\rceil+1\bigr),\qquad D_{\max}=\max_{ij}(W+w).
\]

**Far points.** Suppose a third point is exterior to the short parameter segment \([x_i,x_j]\), at circular distances \(y\ge W\) forward of \(x_j\) and \(z\ge W\) behind \(x_i\). Thus \(w+y+z=L\). Assume \(w<L/2\). After multiplication by the three positive radial denominators, the unperturbed oriented determinant is

\[
 H_0=4\sin(\tau w/2)\sin(\tau y/2)\sin(\tau z/2)>0.
\]

The perturbed determinant divided by \(H_0\) equals \(1+\tau^2b_i/2\) plus an error of magnitude at most

\[
 \frac{\pi^2}{4}\left(\frac{|b_j-b_i|}{wW}+\frac B{W^2}\right)<1.
\]

To obtain this, subtract the common \(b_i\) contribution; the two residual sine terms are bounded by \(\frac{\tau^2}{2}(|b_j-b_i||\sin\tau z|+B|\sin\tau w|)\). Use \(|\sin(2u)|\le2\sin u\) for \(u\in[0,\pi]\), then \(\sin(\pi t/L)\ge2\min(t,L-t)/L\). Both \(\min(y,L-y)\) and \(\min(z,L-z)\) are at least \(W\). The quantity in parentheses is at most \(1/3\) by the chosen \(W\). All such remote points therefore have strictly positive determinant.

**Local points.** Write \(u=x_z-x_i\), \(v=u-w\) for each point in the lifted local interval \([x_i-W,x_j+W]\). If \(H\) is the oriented determinant multiplied by the three radial denominators, then \(J=2H/\tau^3\) tends to the integer

\[
 J_0=wuv+b_i v-b_j u+b_z w.
\]

More precisely, its first term is \(wuv\,\mathrm{sinc}(\tau w/2)\mathrm{sinc}(\tau u/2)\mathrm{sinc}(\tau v/2)\). Its bias terms are \(b_i v\,\mathrm{sinc}(\tau v)-b_j u\,\mathrm{sinc}(\tau u)+b_z w\,\mathrm{sinc}(\tau w)\). From \(|\mathrm{sinc}(x)|\le1\) and \(|1-\mathrm{sinc}(x)|\le x^2/6\),

\[
 24|J-J_0|\le\tau^2 E,\quad E=|wuv|(w^2+u^2+v^2)+4(|b_i v^3|+|b_j u^3|+|b_z w^3|).
\]

Therefore \(3L^2|J_0|>5E\) suffices, using \(\pi^2<10\). The verifier enumerates all local integers, verifies no zeros and exactly \(k-1\) negative determinants per directed chord, and computes an integer circumference threshold satisfying every such strict inequality.

**Why the enumeration is finite.** Take the first base size whose pure periodic region has physical length at least \(2D_{\max}+2A\). In this region is a whole aligned ordinary period with at least \(D_{\max}\) of pure periodic data on either side. Insert any number of periods there. Any local window used by a marked chord extends at most \(D_{\max}\) left or right of its anchor. Windows touching the insertion are made purely of the unchanged repeated motif, and all other windows occur already in the base array. Thus every oriented local triple at every larger size with that residue is covered by the finite sign enumeration. The circumference grows by \(A\) and the number of marked directed chords grows by the certified period count. Distinct local marks have different anchors or different forward spans smaller than half the circumference. Larger arrays thus attain the stated lower bounds once they satisfy the calculated circumference threshold. All earlier sizes are certified separately by the integer coordinates.

The closed-walk, nonlinear optimization and reciprocal-radius LP searches used to discover these tables are unnecessary for their verification.

The same verifier and `full8_certificates.json` establish \(K_8(n)=\lfloor43n/15\rfloor-\mathbf1_{n\in\{37,44,52\}}\) for every \(n\ge23\). The rank-nine two-block continuum certificate is separate and appears in `full9_mixed.md`.
