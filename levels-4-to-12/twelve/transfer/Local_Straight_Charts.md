# Local straight charts on the full circle and the cost of resetting a forbidden-word filter

Let a finite generic configuration admit a point O strictly inside the convex hull of every (n−k+1)-subset. For k≥2 this holds for every configuration after generic perturbation when n≥3k−1; see ../c4lower/fullturn/positive_polar_lift.md. Translate O to zero. Label periodic copies by increasing unwrapped angular coordinate. The full-direction k-sets give an n-periodic physical action word in the rank-k graph, with total weight K on each period. See ../c4lower/fullturn/physical_full_upper.md.

Suppose a forbidden word has a *local signed-chord certificate*: from its action masks alone, marked chords with both endpoints in the word and the before/after membership of other labels *inside the same word* imply an impossible rank-three real order type in increasing abscissa order. The explicit 15- and 16-label tests at rank ten and the 17-label tests at rank eleven have this property. Tests depending on extra physical sites outside the word must be justified separately.

**A short angular sector gives a straight chart.** Take a consecutive segment of physical labels whose unwrapped angles have span less than π. Rotate axes so all of these points have positive first coordinate X. The projective map
$$
             (X,Y)\longmapsto (x,y)=(Y/X,1/X)
$$
sends them into increasing abscissa order. At an actual marked rank-k exchange the supporting direction N=(a,b) has a strictly positive threshold h. For each site in the sector,
$$
   aX+bY>h\quad\Longleftrightarrow\quad y<(a+bx)/h .
$$
This line joins the images of the two exchanging sites. In the angular lift, the two endpoint copies lie within π/2 of the event's sweep angle φ. Every site from the short sector has unwrapped angle within 3π/2 of φ. If it beats the threshold, its cosine is positive, so within that interval its angular difference lies in (−π/2,π/2). Its local lift is consequently the winning copy of that site. Conversely local lift membership at a designated chord agrees with the original halfplane test. Thus every strict signed triangle test required by an isolated local forbidden-word certificate holds in a single ordinary affine chart. Such a forbidden occurrence must span at least π in angle. Generic choice of O avoids antipodal pairs, so the inequality is strict.

**No reset with a deep center.** For n≥3 max(k,L)−1 take O strictly inside every hull after deletion of at most max(k,L)−1 sites. Every open halfplane through O contains at least L sites. If L consecutive sites spanned an angle larger than or equal to π, the open semicircle beginning at the first site's ray would contain fewer than L sites. A generic O avoids antipodal pairs. Consequently no local forbidden word of length at most L can occur anywhere in the circular angular lift. The product transfer then runs cyclically with its proper word history (take the matcher state determined by the preceding L−1 symbols). **K≤floor(p n/q)**, for n≥3 max(k,L)−1, when p/q is an upper bound for that word filter. In particular a finite list of strictly local signed-chord certificates that attains the true straight density immediately bounds all full-direction planar k-set counts by floor(c_k n) beyond this explicit threshold.

**How many times the matcher needs a reset at smaller sizes.** Divide the circle by a generic diameter. Each open semicircle is free of internal occurrences. Start a fresh prefix matcher at the start of each of these two runs. Each run is accepted. There is a sharper statement for long label periods. Let the maximum length of any forbidden word be L and suppose n≥3L. For every actual forbidden occurrence, consider the cyclic interval of the gaps between its first and last label. It contains at most L−1 gaps and their total angular length exceeds π. Any two such intervals have a common gap, since disjoint gap sets would consume more than 2π. Any family of pairwise intersecting circular intervals of at most L−1 gaps, with n≥3L, has a common gap. Indeed fix one member A. Every member meets A, so every member is contained in the enlargement of A by L−2 gaps on either side. This enlargement has at most 3L−5 gaps, leaving a gap outside the union. Open the circle there. The intervals now lie on a line, and pairwise intersection implies common intersection. Choose a gap in that common intersection as the starting cut. Reading all n labels thereafter contains no forbidden word internally. This also holds when the original circular word has no forbidden occurrences.

**Cost of losing the match history.** On the product of the physical transfer with the prefix matcher, let H be any integer potential satisfying H(u,s)≥qe−p+H(v,s') on allowed transitions, with empty matcher state 0. Let
$$
 \delta=\max_{u,s}\bigl(H(u,0)-H(u,s)\bigr),
$$
where the maximum ranges over product states that can occur at a segment end. If the implementation identifies an inactive prefix state with the empty state at a given physical matrix, use its common potential. Every angular segment that avoids internal forbidden words may start with empty history. Telescoping on its transitions and adding over the two semicircle segments gives
$$
 K\le\left\lfloor (pn+2\delta)/q\right\rfloor .
$$
For n≥3L, use the single cut just proved to get K≤floor((pn+δ)/q). The telescoping uses the very same physical matrix on both sides of each reset. No labels are added. The same reasoning applies with a projected physical transfer provided the projection preserves labeled words and sends the periodically repeated cuts to the same states. The scalar pruning of dominated successors does not on its own preserve local word labels.
