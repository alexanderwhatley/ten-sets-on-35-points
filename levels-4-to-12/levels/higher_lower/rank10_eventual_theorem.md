# Exact eventual straight-line formula at rank ten

For all sufficiently large integers $n$, writing $r=n\bmod97$,
$$
 S_{10}(n)=\left\lfloor\frac{307n}{97}\right\rfloor-20+
 {\bf1}_{\{5,6,12,18,30,35,42,48,60,72,90\}}(r).
$$
Here $S_{10}(n)$ counts the largest possible number of exchanges across rank ten in a half-turn of $n$ ordinary straight lines. The unrestricted pseudoline density is $111/35$, strictly larger than the ordinary density $307/97$. At the first exceptional finite size, $S_{10}(85)=248<249=M_{10}(85)$.

## Upper bound

The two short physical words in `../automaton/rank10_short_words.txt` each force an unrealizable orientation pattern. The exact finite transfer after excluding them has a full-vector return of length 97 and gain 307. Its scalar output `../automaton/finite10_short_final.log` is the displayed upper bound, denoted by $U(n)$, for all $n\ge201$.

## Two boundary sources

There is an ordinary growing capped arrangement with $423$ sites and $1319$ marked chords. There is another with $382$ sites and $1189$ marked chords. Their residues are 35 and 91. Exact integer determinant checks verify each count and identify an interior native period whose insertion adds 307 switches and 97 sites. The first arrangement uses integer abscissae and offsets from `caps/k10n423_highprecision.json`. The second uses `caps/k10n382_freeWIDFX.json`.

The residue-35 interior chart communicates with the fixed $307/97$ chart $W$. A single segment interpolating the 97 positive gaps and the 97 periodic offsets joins them. After a positive similarity, cyclic relabeling and constant offset normalization, both endpoints have the same horizontal period. Every signed determinant of a prescribed triple is a cubic polynomial on the segment. Its Bernstein coefficients, with subdivision when needed, verify positivity on the whole closed interval. The distant paired comparisons have a uniform quadratic bound. This certificate and both endpoint identifications are in `rank10_r35_transport.json`.

The segment gives geometric transitions in both directions that preserve all 307 specified switches per group of 97 consecutive sites. To see this, vary the interpolation parameter by $1/Q$ in each successive period, kept at the endpoint value before and after the ramp. On the compact parameter interval the finitely many relevant normalized determinants have a positive common margin. Any bounded window in the ramp approaches the determinant of a single interpolated periodic chart uniformly as $Q$ increases. The distant upward-parabolic comparisons are uniform as well. A sufficiently large finite $Q$ therefore gives the required ordinary transitions. The exact ramp check for $Q=1{,}073{,}741{,}824$ verifies $1{,}033{,}776$ and $1{,}033{,}814$ signed subinterval tests in the two directions.

Insert sufficiently many copies of the residue-35 period before changing charts. Create a long plateau of $W$ between the two transitions, with constant native or donor periods immediately on both sides of every interface. All four charts involved have bounded offsets $b$ in coordinates $y=x^2+b$, and all relevant marked chord slopes have bounded $m-2x_i$ relative to their originating site. A site at signed displacement $v$ lies above the supporting line whenever $v^2-(m-2x_i)v+b-b_i>0$. Hence a common finite interaction radius suffices. Constant periods inserted beyond this radius do not change the scored boundary pieces. Pick all period padding in whole groups of 97. The normalized boundary intercept of the enlarged residue-35 cap is unchanged.

## The two independent changes

On $W$, a unit of normalized deficit 5 can be inserted using 164 sites with 519 marked chords. A unit of normalized deficit 7 can be inserted using 152 sites with 481 marked chords. The native block has 97 sites with 307 marks. Arbitrary finite or doubly infinite concatenations are certified by `rank10_compact_tiles.json`. The checker enumerates every two-block predecessor and successor context of every marked chord and excludes all potential more distant lower points by an exact quadratic inequality. These blocks share a common cut inside the native chart. Thus if the source has size $n_0$ and score $v_0$, every sufficiently well insulated insertion with $a,b,c\ge0$ has size $n_0+164a+152b+97c$ and at least $v_0+519a+481b+307c$ switches.

## Residue arithmetic

Put $z=307r\bmod97$ in $\{0,\ldots,96\}$ and
$$
 h(r)=97U(n)-307n+1940.
$$
Then $h(r)=-z$ on ordinary residues and $h(r)=97-z$ on the eleven bonus residues. The maximal starting value is $h(35)=22$. An inserted block of type 5 or 7 subtracts its deficit from the normalized value. Modulo 97 the resulting residue is correct automatically.

For an ordinary target residue, the required deficit is $22+z$. The number 22 equals $3\cdot5+7$, and every integer at least 24 belongs to the numerical semigroup $\langle5,7\rangle$. This covers every ordinary residue except $z=1$, which is $r=91$. For the bonus targets, the required values $z-75$ are
$$
0,\ 5,\ 7,\ 10,\ 12,\ 14,\ 15,\ 17,\ 19,\ 20,\ 21.
$$
Every one belongs to $\langle5,7\rangle$. The residue-91 source attains the remaining case without an insertion. After making the finite number of necessary changes for each residue, the score increases by 307 under arbitrary native period extension. Taking the largest of the 97 finite starting thresholds proves the eventual formula.

## Reproduction

~~~sh
python flexible_transport.py rank10_r35_transport.json --ramp 1073741824
python compact_defect_tiles.py --phases 41
python rank10_prefix_check.py rank10_finite_prefix.json
~~~

The first command uses the shared verifier modules in `../automaton/rank10_geometry/`. The separate all-length brackets and smaller elementary cutoffs are in `rank10_compact_bound.json` and `rank10_combined_finite.json`.
