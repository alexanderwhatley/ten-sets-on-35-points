# Joining physical cut states and reflecting the terminal boundary

Fix rank k in a complete monotone weakly separated path on n ordered physical labels. Process labels from smallest to largest, as in the physical transfer of `../stretchability/physical_transfer.cpp`. At an interior cut, exactly k chronological exchange events are pending. Their outgoing labels have been processed and their incoming labels are on the right of the cut. Number the k+1 open time zones between these events from 0 through k.

For a left history, its gain mask G records whether some processed label is absent at an earlier state in zone i and present at a later state in zone j. In particular G(i,i)=1 precisely when some complete internal exchange occurs in zone i. The last column G(i,k) vanishes in the interior graph because the final set contains only right-hand labels there.

A terminal cap, viewed with labels and chronological time both reversed, is an initial cap on k labels. Write P(H) for the maximum internal score of such an initial cap with gain mask H. Define R(H)(i,j)=H(k−j,k−i). The cap represented by H can be attached to a left history at state G exactly when

\[
 G\mathbin{\&}R(H)=0.
\]

Only the pairs 1≤i≤j<k need to be checked, because each unreversed mask has a zero last column. The optimal suffix score from G is therefore
\[
 T(G)=k+\max_{H:\ G\mathbin{\&}R(H)=0}P(H).
\]

## Proof

Record each left exchange event by its two physical labels if both endpoints lie to the left, or by its outgoing label and a vacancy if it is pending. The reflected right cap also has k pending events. Reverse their chronological order and reflect each physical label. Its pending records now contain the incoming right label only. Match the pending records on both sides in their chronological order.

Inside a time zone, at most one side may have an internal exchange. Indeed, if both sides do, the states before and after all the zone's events have a gain on the left and a loss on the right. Each side evolves by strictly increasing physical label sum on every internal exchange, so neither of its initial and final k-subsets can coincide when that side has an event. The resulting left gain and right loss violate increasing weak separation. This is exactly the shared-diagonal obstruction.

Suppose the two internal histories change on disjoint time zones. Merge their chronological records, retaining the unique internal event order in each zone. Each matched pending pair replaces a selected label on the left by a larger unselected label on the right. Reversed-time internal exchanges on the right also replace a smaller original label by a larger one. At each chronological state the left and right occupancy counts sum to k, because a complete exchange internal to either side leaves their sizes alone and each matched event transfers one mark from left to right.

For zones i<j, an earlier-to-later violation across the physical cut consists of a newly selected LEFT label together with a newly unselected RIGHT label. Their occurrence is precisely G(i,j)=R(H)(i,j)=1. The times witnessing both conditions can be chosen simultaneously: within either endpoint zone at most one side varies, so choices from one history do not restrict the other. Conversely, without such a shared bit there is no cross-cut violation. The two original histories already obey the required condition among labels on their own side. Their merge is therefore monotone and strongly separated. This proves both necessity and sufficiency.

The left prefix reward counts its internally completed events. The reflected cap's P(H) counts the events entirely on the right. The k matched pending events complete in the suffix, giving the additive term k. A cap of the same or smaller mask with at least the same score can replace a larger-mask cap at every left state. Sorting cap types by decreasing score and removing dominated masks preserves T(G).

## Independent checks and finite transfer

The standalone program `physical_cap_check.cpp` tests the disjointness formula against explicit sequential right-boundary completion. The tests agree at every one of the 99,355 rank-eight states and 634,710 rank-nine states. Their undominated cap counts are 2,289 and 9,562, respectively. Rank ten has 41,688 undominated caps from 443,535 initial boundary states.

Initialize the interior backward dynamic program at V₀(G)=T(G). At each additional interior label use
\[
 V_{m+1}(G)=\max_{G\to G'}\bigl(w(G,G')+V_m(G')\bigr).
\]
The weight w is the number of physical exchange arcs ending at that label. For n=2k+m, the desired maximum is the largest value P(G)+V_m(G) over possible left cap states. An exact constant coordinatewise difference between two complete V-layers propagates to all future rows. At ranks eight, nine, and ten these layer equalities occur at n-pairs (142,157), (225,278), and (104,139), with gains 43,160,111. The independent ordinary simple-wire rank-eight transfer obtains the same all-n scalar values and verifies its own full-layer difference at n-pair (156,171).

The program `physical_projected.cpp` reconstructs optimizing left and right cap histories, matches their chronological event lists, and checks each resulting exchange by expanding it to an ordinary reduced word of adjacent transpositions. Its geometric output gives the outgoing label, incoming label, and all k−1 other selected labels at every event.
