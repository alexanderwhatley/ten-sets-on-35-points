"""Check all 29 local obstructions and exclude every avoiding 109-step circular walk."""
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path

from verify_local_brackets import orientation_obstruction

HERE = Path(__file__).resolve().parent
LENGTH = 109
BUDGET = 8

def main():
    if not __debug__:
        raise RuntimeError("Run without the Python -O flag for the local bracket checks")
    records = json.loads((HERE/'rank12_forbidden109.json').read_text())
    assert len(records) == 29
    forbidden = set()
    for rec in records:
        assert len(rec['word']) <= 20
        orientation_obstruction(12, rec)
        forbidden.add(tuple(map(tuple,rec['word'])))
    assert len(forbidden) == len(records)
    prefixes = {w[:i] for w in forbidden for i in range(len(w))}
    @lru_cache(None)
    def advance(prefix, letter):
        candidate = prefix+(letter,)
        if any(candidate[-len(w):] == w for w in forbidden):
            return None
        return next(candidate[i:] for i in range(len(candidate)+1) if candidate[i:] in prefixes)

    edges = defaultdict(list)
    for line in (HERE/'rank12_opt109.tsv').read_text().splitlines():
        u,v,e,s,d = map(int,line.split())
        assert 0 <= d <= BUDGET
        edges[u].append((v,(e,s),d))
    assert len(edges)==333 and sum(map(len,edges.values()))==413
    ids = {(v,()): i for i,v in enumerate(edges)}
    work = list(ids)
    product = []
    for u,prefix in work:
        src = ids[u,prefix]
        for v,action,d in edges[u]:
            new_prefix = advance(prefix,action)
            if new_prefix is None:
                continue
            vertex = (v,new_prefix)
            if vertex not in ids:
                ids[vertex] = len(work)
                work.append(vertex)
            product.append((src,ids[vertex],d))
    n = len(work)
    assert n == 662
    # Bits identify starting product vertices. Each slice tracks one exact accumulated cost.
    table = [[0]*n for _ in range(BUDGET+1)]
    table[0] = [1<<u for u in range(n)]
    for _ in range(LENGTH):
        nxt = [[0]*n for _ in range(BUDGET+1)]
        for u,v,price in product:
            for spent in range(BUDGET+1-price):
                nxt[spent+price][v] |= table[spent][u]
        table = nxt
    assert all(not (row >> v & 1) for v,row in enumerate(table[BUDGET]))
    print(f"{len(records)} forbidden words verified; {n} product states; no avoiding return of length 109 and cost 8.")

if __name__ == '__main__':
    main()
