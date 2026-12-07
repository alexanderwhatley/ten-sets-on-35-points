# An exact finite transfer along the physical label order

Fix a level \(k\). A complete path on \(n\) labels is a chronology of exchanges \(a\to b\), \(a<b\), starting at the first \(k\) labels and ending at the last \(k\). Its active sets \(A(s)\) and \(A(t)\) at any two nonevent times \(s<t\) must satisfy
\[
 a<b\quad\hbox{for every }a\in A(s)\setminus A(t),\quad b\in A(t)\setminus A(s). \tag{1}
\]
Gaetz et al., Proposition 2.3, proves that these are exactly the one-level paths of reduced wiring diagrams. A reduced word reaching the final \(k\)-set can be completed to full reversal without further exchanges at the designated level, by finishing the two separate blocks. The transfer below preserves every actual exchange endpoint and its chronological position.

## The interface at a label cut

Process physical labels \(1,\ldots,n\) in their numerical order. At the cut after \(j\), let \(L(t)=A(t)\cap[j]\). An exchange with both ends in \([j]\) is internal. An exchange whose first endpoint is in \([j]\) and whose second endpoint is to its right is pending. A pending exchange removes one left label. Therefore exactly
\[
 m=\min(j,k)-\max(0,j-n+k)
\]
pending exchanges span the cut. List their times in chronological order. They partition the time line into gaps \(I_0,\ldots,I_m\), including the two infinite end gaps. A partial history is the chronologically ordered list of its internal and pending events, with the originating label of each pending event. Histories are considered up to order-preserving reparameterization. Physical ordering will keep these labels when an event later receives its second endpoint.

For \(0\le i\le j\le m\), set \(G_{ij}=1\) if there exist nonevent times \(s\in I_i,t\in I_j\), \(s<t\), with \(L(t)\setminus L(s)\ne\varnothing\). Within a gap left cardinality is constant. Its diagonal bit is set precisely when it contains an internal exchange. In particular, a zero diagonal means that \(L\) is constant throughout the gap.

## Adjoining the next physical label

Write \(v=j+1\) for the new largest label and \(w(t)\) for its binary active status. Its initial status is \(a=\mathbf 1_{v\le k}\) and its final status is \(b=\mathbf 1_{v>n-k}\). There are two types of change.

1. At an old pending event, either continue the pending event or end it at \(v\). Ending it changes \(w\) from zero to one. No previous internal event changes \(w\).
2. At a new departure from \(v\) to a still larger, as yet unprocessed label, change \(w\) from one to zero. The event belongs to an old gap. There is at most one new departure in that gap, since no entry can occur away from an old pending event.

A new departure may occur only where \(G_{ii}=0\). Indeed, if its gap contains an internal left exchange as well, take a time before both and a time after both. In that gap the left-cardinality stays constant, while its sum of labels strictly increases across one or more internal exchanges. There is a later-only old left label, and \(v\) is earlier-only. Since \(v\) is larger than every old left label, (1) fails. This shows that a new departure can be inserted in a unique chronological slot: the gap is empty of all older events.

Enumerate all choices of ended old events and new-departure gaps consistent with these conditions and the two endpoint statuses. The new-departure gaps split into two fine cells, on which \(w\) is one and zero. Every other old gap remains one fine cell; its \(w\) is constant. For a fine cell \(C\), write \(i(C)\) for its old gap and \(w(C)\) for its status. Reject the transition exactly when there are ordered fine cells \(C,D\) with
\[
 w(C)=1,\quad w(D)=0,\quad G_{i(C),i(D)}=1. \tag{2}
\]
This precisely tests (1) on the newly enlarged left set. A new violation can only have \(v\) as its earlier-only label paired with a later-only old label. The old existential bit remains exact on the specified cells: split gaps have constant old left set, and gaps with varying left set were never split. For two cells from the same split gap their old gain bit is zero. Thus (2) is necessary and sufficient on any partial history with the prescribed \(G\).

Delete the boundaries corresponding to old pending events that end at \(v\). Keep the boundaries at old pending events that continue and at the newly created departures. The fine cells aggregate into the new gaps, and the new matrix is
\[
 G'_{pq}=\bigvee_{C\subset I'_p,\ D\subset I'_q,\ C\preceq D}
 \left(G_{i(C),i(D)}\ \lor\bigl(w(C)=0\ \mathbin{\&}\ w(D)=1\bigr)\right). \tag{3}
\]
For \(C=D\), a diagonal old gain is possible in a blocked, unsplit cell; the status of \(v\) is constant there. A set gain in the enlarged left part comes from either an old label or \(v\). This proves (3) directly, including diagonals. The new pending count is \(m'=m+a-b\). The score of a transition is the number of old pending events ending at \(v\).

## Exactness

Start at the empty left history with a single gap and zero matrix. Every complete physical path gives a unique transition sequence by restriction at its successive cuts. Conversely, take any accepted transition sequence. Given a partial representative, end the specified old events and insert the new pending events into the specified empty gaps. All labels move according to their prescribed binary statuses, every internal event replaces a smaller label by a larger one, and (2) ensures (1) for the enlarged labels at all pairs of times. Formula (3) gives its exact next state. Induction reaches \(m=0\) at the far endpoint. There every event has two physical labels, the initial and terminal sets are correct, and its cardinality stays \(k\) throughout. Thus the sequence yields a full monotone weakly separated path. The insertion into a gap without any old events is chronologically unique, so multiplicities count individual paths exactly. In particular the sum of transition scores is the path's number of exchanges.

There is no need to retain numerical event times. For reconstruction maintain the ordered event records and their pending flags. Old pending slot \(r\) contains an actual earlier origin and is closed by bit \(r\) in `ends`. Bit \(i\) in `starts` inserts a fresh pending origin equal to the current label just before old pending slot \(i\), or in the final gap if \(i=m\). Because each such old gap contains no older internal event, this also fixes the position in the full chronological record.

For \(n\ge2k\) there are \(k\) initial-only transitions \((a,b)=(1,0)\), followed by \(n-2k\) interior transitions \((0,0)\), and finally \(k\) terminal-only transitions \((0,1)\). For \(n<2k\) use the stated indicator formulas directly; overlap labels have \((a,b)=(1,1)\). Every reachable interior state can be completed: at each terminal-only transition let the new label enter at one chosen pending event and stay active thereafter. It never loses, so (2) passes and the pending count drops by one.

The interior transfer is a finite directed multigraph with at most \(2^{(k+1)(k+2)/2}\) states, one unit of denominator per physical label and the number of ended events as reward. The usual maximum cycle mean therefore equals the limiting pseudoline density. Upper bounds follow by removing cycles and bounding the residual acyclic path. A maximal cycle can be reached from the initial states by definition and completed at any repetition by the preceding terminal construction. This proof is independent of the simple generalized-wiring normalization. It does not assert that all cycles are stretchable by affine lines.

## Implementation and checks

`physical_transfer.cpp` implements exactly the preceding rules, with matrix bit \((i,j)\) stored at index \(j(j+1)/2+i\). Finite mode computes path counts, maximized rewards, and extremal multiplicity. The full counts are signed 64-bit diagnostic data and should be used only where they fit; future larger runs should discard full counts or use exact integers. Compile with `g++ -O3 -std=c++20`.

| Interior rank | Reachable states | Labeled transitions |
|---:|---:|---:|
| 5 | 515 | 9,779 |
| 6 | 2,799 | 81,471 |
| 7 | 16,242 | 706,119 |
| 8 | 99,355 | 6,324,527 |

At \((n,k)=(9,4)\) and \((10,4)\), full path counts are 259,543 and 2,919,364, with 18 and 2 extrema. At \((10,5)\) the figures are 4,419,770 and 896. These agree with independent direct chronological DFS of all complete paths. For \(n=11,\ldots,16\) at rank five, maximum lengths are \(17,19,22,24,26,29\) and extremal multiplicities \(2,115,8,36,162,1\). An independent maximum-clique enumeration on same-rank strongly separated sets obtains each of those six multiplicities. In particular, exactly one n=16 rank-five path of length 29 occurs among 97,719,156,805,304 complete paths.
