# Simultaneous straight-line densities at the fourth and fifth levels

For an arrangement on n wires, let (E₄/n,E₅/n) denote the two normalized membership-exchange counts. Consider all subsequential limits over n→∞. With the protected-ranks upper calculation in higher_upper, this limit region for straight lines equals the closed convex polygon whose vertices in counterclockwise order are

(0,0), (2,1), (21/10,6/5), (23/11,14/11), (2,3/2), (17/9,5/3), (4/3,20/9), (1,7/3), (6/7,16/7), (5/7,15/7), (0,1).

## Polygon upper bound

Every ordinary straight-line sweep is a reduced pseudoline sweep. The protected-ranks automaton gives the same polygon as an upper bound for those sweeps, using a rational potential for each facet. See higher_upper. All the geometric assertions below are verified independently of the pseudoline lower or its state labels.

## Periodic realizations

For each of the nine vertices with both coordinates positive, witnesses/4_5_j.json gives a positive horizontal period H, increasing horizontal coordinates X_i on that period, and integer offsets B_i. Set X_(i+hq)=X_i+hH for all integers h and use points (X_i, X_i²+B_(i mod q)). The function complete_counts in verify_joint.py independently counts all simple exchanges per period. It checks for collinearities at the requested boundary ranks. A rank-k exchange occurs on a chord with exactly k−1 points strictly below and no third point on the line.

All checks are finite. With minimum horizontal gap d>0 and offset spread S, an outside point at horizontal distance u from the nearer end of a chord of width w lies higher than the chord whenever uw>S, by comparing its quadratic excess u(u+w) with the offset contribution ≤S(1+u/w). A chord with sufficiently many intervening sites has k internal sites whose distances to each end exceed √S. All are strictly below it. The verifier takes g=floor(√S/d)+1 and only tests spans at most 2g+k. These same constants show that finite truncations have the stated counts per site up to O(1/n). A finite general-position perturbation preserves all the prescribed rank counts when no tied crossing affects a protected boundary.

The point (0,0) is realized by points (i,−i²). Each fixed shallow rank has only k exchanges, all near the ends in label order. For (0,1), take n−4 points on the positive parabola, whose lowest envelope has n−5 switches, then arrange four auxiliary lines below the others throughout an interval containing all original crossings. Outside that interval the ordering of the original lines is fixed on each side. Only the first five original lines on a given side can then appear in a rank-four or rank-five exchange. The added or lost end effects are bounded independently of n.

## Convex combinations

Place two line arrangements in narrow banks about two crossing macro lines, with all internal crossings of the first bank compressed to a private interval where it is lower, and those of the second bank compressed into a later interval where it is lower. If f_i is an original affine line, the new line is L(t)+ε² f_i((t−T)/ε). For small ε the slopes belonging to the two macro banks are strictly separated, the two private intervals are disjoint, and all interbank crossings occur in between. At each fixed rank k not exceeding the size of either bank, a cross-bank exchange transfers a mark from the first bank to the second. All k marks transfer once. Thus exactly k additional switches occur at that rank beyond the two original counts. Using large samples from the desired two configurations and then joining gives all convex combinations in the limit. A diagonal sequence gives arbitrary real mixing weights and closedness. Since the upper and lower polygons agree, the region is exact.
