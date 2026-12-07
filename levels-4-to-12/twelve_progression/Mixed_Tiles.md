# Six exact residue families from two compatible tiles

The certificate accompanying *Infinitely many finite rank-twelve gaps* checks directed separation at all four ordered junctions between a 41-site tile with 140 exchanges and a 109-site tile with 372 exchanges. Their common cut state is twelve consecutive labels, and all states have diameter at most 20.

Take nonnegative integers \(a,b\) with \(a+b\ge2\), and concatenate \(a\) short tiles and \(b\) long tiles in any order. Set \(n=41a+109b\). Cut at the first tile boundary and at the next one; each direction between the two cut blocks goes through at least 41 physical steps. The two-cut wrapping proof therefore applies and gives
\[
 K_{12}^{\mathrm{ps}}(n)\ \ge\ 140a+372b
      =\frac{140n-8b}{41}.
\]
The same inequality for a single tile follows from the explicit 41- and 109-wire reversal words.

For \(0\le b\le5\) we have \(0\le8b<41\), so the right side is the closed-walk upper bound \(\lfloor140n/41\rfloor\). This proves exactness at all sizes in the following six progressions. In the first row take \(a\ge1\), and in the other rows take \(a\ge0\).

| Long tiles \(b\) | Number of sites | Residue modulo 41 | Exact pseudoline count |
|---:|---:|---:|---:|
| 0 | \(41a\) | 0 | \(140a\) |
| 1 | \(109+41a\) | 27 | \(372+140a\) |
| 2 | \(218+41a\) | 13 | \(744+140a\) |
| 3 | \(327+41a\) | 40 | \(1116+140a\) |
| 4 | \(436+41a\) | 26 | \(1488+140a\) |
| 5 | \(545+41a\) | 12 | \(1860+140a\) |

For every \(n\ge4320\), choose the unique \(b\in\{0,\ldots,40\}\) with \(109b\equiv n\pmod{41}\), which exists because \(\gcd(109,41)=1\). Then \(n-109b\ge0\): a negative multiple of 41 would force \(n\le109\cdot40-41=4319\). Thus the construction applies at all these sizes, and
\[
 0\le140n-41K_{12}^{\mathrm{ps}}(n)\le320,\qquad
 0\le\left\lfloor\frac{140n}{41}\right\rfloor-K_{12}^{\mathrm{ps}}(n)\le7.
\]
The row with one long tile also has the proven strict straight-line deficit. The other five rows determine generalized counts.
