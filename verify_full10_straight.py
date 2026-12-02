"""Count all classical rank-ten sets of the explicit integer clouds."""
from itertools import combinations
from pathlib import Path
import json
def count_points(P,k):
    n=len(P);out=0
    assert len({tuple(a)for a in P})==n
    for i,j in combinations(range(n),2):
        x,y=P[i];u,v=P[j];vals=[(u-x)*(P[z][1]-y)-(v-y)*(P[z][0]-x)for z in range(n)if z not in(i,j)]
        assert all(vals)
        s=sum(z<0 for z in vals);out+=int(s==k-1)+int(n-2-s==k-1)
    return out
if __name__ == "__main__":
    P = json.loads(Path(__file__).with_name("full10_straight35.json").read_text())
    assert len(P) == 35 and all(len(x) == 2 and all(type(t) is int for t in x) for x in P)
    assert count_points(P, 10) == 110
    print("35 distinct integer points in general position, exactly 110 ten-sets.")
