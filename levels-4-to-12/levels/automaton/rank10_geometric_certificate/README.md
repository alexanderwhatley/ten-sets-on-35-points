# A finite certificate for the ordinary rank-ten construction

For a planar point configuration, count chords with positive horizontal orientation and exactly nine points strictly below the supporting line. The maximum $S_{10}(n)$ equals the maximum number of rank-ten exchanges in a straight half-sweep on $n$ sites.

This certificate proves the following lower bound for every $n\ge 1064$:

$$
S_{10}(n)\ \ge\ U(n)=\left\lfloor\frac{307n}{97}\right\rfloor-20+
\mathbf 1_{n\bmod97\in\{5,6,12,18,30,35,42,48,60,72,90\}}.
$$

The separate finite transfer certificate bounds $S_{10}(n)$ from above by the same function for $n\ge201$. The two results give equality for all $n\ge1064$.

## Eleven-source certificate for all sizes from 1064 onward

Run `python verify_compact_sources.py`. Its `compact_sources.json` gives the final integer abscissae and offsets of eleven drawings. It recounts every marked rank-ten chord directly, verifies the same three blocks as the two-source proof below, and checks every possible neighboring context at each cut.

For a mark originating in an old left or right piece, the desired opposite-side negative and zero counts come from the original exact drawing. If the quadratic lower bound makes every opposite point strictly above, those counts persist. Otherwise check all possible first and second opposite blocks. With two blocks in place, the quadratic lower bound is positive and increasing beyond them. With exactly one intervening block, the checker explicitly includes the opposite finite end. If the marked endpoint crosses the cut, its coordinates are verified in every choice of the next block.

For a mark originating inside an inserted block, two neighboring blocks on either side are already checked by the interior-block certificate. When a finite end lies directly adjacent or beyond exactly one block, the validator compares that end's signed contribution with that of the infinite two-block reference context. With two intervening blocks, each finite end site is bounded separately by its distance to the cut plus two complete horizontal periods. Positivity and monotonicity of its quadratic separation exclude any negative or zero sign. This covers both ends of every finite word, including words of length one and two.

The eleven ordinary seeds include $(224,689),(229,705),(188,575)$ and a 189-site drawing, together with seven native boundary configurations. Every supplied seed is tested against all block contexts. The arithmetic progression test finds 97 attaining classes. The largest initial size is 1160, establishing the uniform bound after 1063. A seed below 201 is increased by whole reference periods before comparing with the established upper formula.

## The independent two-source cutoff of 2462

Run `python verify.py` in this directory. The program reads `coordinates.json` and uses Python's standard library. It verifies all three interchangeable blocks, constructs both finite integer drawings, counts each designated chord, checks the geometric conditions for insertion, and evaluates all 97 progressions. The images of the finite coordinates are specified entirely by the integer input. Neither an optimizer nor a topological classification is required for the lower bound.

The code writes each point as $(x_i,x_i^2+b_i)$. For a chord $(i,j)$, set $d=x_j-x_i$ and $\ell=d+(b_j-b_i)/d$. At a point $(x_i+v,(x_i+v)^2+b)$, the vertical separation from the chord is

$$
v^2-\ell v+b-b_i.
$$

All sign tests use the equivalent integer expression after multiplying by $d$. The checker certifies that each selected chord has nine negative signs and precisely two zero signs. The zero signs are its endpoints. For each finite construction, a sufficiently small perturbation therefore removes unrelated collinearities and repeated exchange times while preserving every selected chord.

## The three blocks

The supplied blocks have $(97,307)$, $(164,519)$ and $(152,481)$ sites and designated chords. Distinct marked pairs are counted by their left endpoints. All horizontal periods have the same basic unit $D$. Each block has horizontal length at least $D$. Its offsets satisfy

$$
-D^2/50\le b_i\le D^2/10,\qquad |\ell|\le D/2
$$

on every designated chord. In an arbitrary concatenation, all block sites at distance greater than $D$ from a marked origin lie strictly above the chord. The checker tests the two adjacent blocks on either side, accounting for every point within $2D$. It verifies all choices of these blocks. When an endpoint crosses a boundary, the checker verifies that every permitted following block supplies precisely that endpoint. These tests prove the indicated chord counts in an arbitrary two-sided sequence of the three blocks. The 97-site block is called the reference block.

## The two finite cuts

The checker reconstructs a 423-site drawing with 1319 designated chords and a 382-site drawing with 1189. A small affine adjustment on each exterior piece makes the central sites agree exactly with the reference block around a cut at site 195 and 154, respectively. These values attain $U(423)$ and $U(382)$. An independent integer count tests every designated chord against its entire finite drawing. After an integer quadratic bound disposes of remote sites, there are no approximations in the count.

Translate the cut to abscissa zero and divide horizontal distances by $D$. In each finite drawing the 97 sites on either side of the cut agree with the reference coordinates and labels. All finite sites within distance $D$ are checked individually. For every exterior site at distance $g>D$ from the cut, with offset $b$, the checker verifies

$$
g^2-\tfrac12Dg+b-D^2/10>0.
$$

This lower bound increases with $g$ on this range. Thus for a marked origin in any inserted block, every exterior site that could differ from the bi-infinite reference continuation lies strictly above the chord. The omitted points of the reference continuation also lie above, by the block bounds.

Now insert an arbitrary finite word of the three blocks and translate the right half by its total horizontal length, preserving every old site's offset. This amounts to a single affine shear on the physical right-hand drawing. All marks originating inside the inserted blocks are valid by the preceding paragraph.

For an old marked chord, let $g$ be the distance of its origin from the cut, and let $t$ be $\ell$ or $-\ell$ according to which sign points towards the opposite side. First test whether every old opposite-side point is strictly above, $2g\ge t$, and

$$
g^2-tg-D^2/50-b_i>0.
$$

If all three conditions hold, the endpoints are on the same side. The opposite old sites shift farther away, which increases their separation from the chord. Every newly inserted site also lies above the chord. The original nine negative signs remain valid. This accounts for 1170 and 1040 marks in the two drawings.

Each remaining mark, 149 in each drawing, has both reference endpoint coordinates and a designated reference-block row. Its own-side point comparisons survive. Its opposite-side comparisons before insertions agree with the infinite reference continuation, because the first period matches and the exterior inequality excludes all later differences. After insertion the same argument identifies its opposite-side comparisons with those of the corresponding mixed block sequence. For a left origin whose second endpoint lies beyond the cut, the block checker has explicitly verified that endpoint's coordinates in every possible next block. Thus these marks retain their nine negative signs and their two endpoints.

## Reaching all 97 classes

Starting from either pair $(n_0,s_0)=(423,1319)$ or $(382,1189)$, every $a,b,c\ge0$ gives a drawing with

$$
n=n_0+164a+152b+97c,\qquad S_{10}(n)\ge s_0+519a+481b+307c .
$$

The finite search over $0\le a,b<97$ exhibits an attaining construction for all 97 residues. From each such start one can increase $c$ without changing the gap to $U$. The largest selected start is $2558$, obtained from the 382-site donor and multiplicities $(a,b)=(4,10)$. The preceding member of that progression is $2461$. Every residue therefore attains $U(n)$ at every size $n\ge2462$.
