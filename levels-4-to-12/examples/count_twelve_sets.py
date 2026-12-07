"""Count directed 11-edges of finite integer configurations by circular order."""
from functools import cmp_to_key
from pathlib import Path
import argparse
import json

def count(points, k):
    n = len(points)
    assert n >= 2 and len({tuple(p) for p in points}) == n
    assert all(len(p) == 2 and all(type(v) is int for v in p) for p in points)
    def det(u,v):
        return u[0]*v[1] - u[1]*v[0]
    def upper(u):
        return u[1] > 0 or (u[1] == 0 and u[0] > 0)
    def compare(u,v):
        if upper(u) != upper(v):
            return -1 if upper(u) else 1
        d = det(u,v)
        return (d < 0) - (d > 0)
    total = 0
    for j,(x,y) in enumerate(points):
        rays = [(u-x,v-y) for i,(u,v) in enumerate(points) if i != j]
        rays.sort(key=cmp_to_key(compare))
        # Every collinear triple would give two coincident rays at an endpoint.
        assert all(compare(a,b) != 0 for a,b in zip(rays,rays[1:]))
        m = len(rays)
        twice = rays+rays
        stop = 1
        for i,u in enumerate(rays):
            stop = max(stop,i+1)
            while stop < i+m and det(u,twice[stop]) > 0:
                stop += 1
            total += (stop-i-1 == k-1)
    return total

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',nargs='?',type=Path,default=Path(__file__).with_name('finite12_witnesses.json'))
    args = parser.parse_args()
    data = json.loads(args.data.read_text())
    assert set(map(int,data)) == {17*m for m in range(3,26)}
    for n,points in sorted(((int(s),p) for s,p in data.items())):
        assert len(points) == n and n % 17 == 0
        val = count(points,12)
        assert val == 58*(n//17)
        print(f'{n} points in general position, {val} twelve-sets.')

if __name__ == '__main__':
    main()
