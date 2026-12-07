"""Check geometric obstructions, the cyclic word filter, and both compatible affine tiles."""
from collections import defaultdict, deque
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

from verify_local_brackets import orientation_obstruction

HERE = Path(__file__).resolve().parent

def require(condition, message):
    if not condition:
        raise ValueError(message)

def forbidden_automaton():
    records = json.loads((HERE/'rank12_forbidden109.json').read_text())
    require(len(records) == 29, "Wrong number of obstruction records")
    for record in records:
        require(len(record['word']) <= 20, "Oversized word")
        orientation_obstruction(12,record)
    words = {tuple(map(tuple,r['word'])) for r in records}
    require(len(words) == 29, "Duplicate obstruction record")
    prefixes = {word[:i] for word in words for i in range(len(word))}
    @lru_cache(None)
    def advance(prefix, letter):
        word = prefix + (letter,)
        if any(word[-len(w):] == w for w in words):
            return None
        return next(word[i:] for i in range(len(word)+1) if word[i:] in prefixes)
    return advance

def check_excursion_file(path, expected_edges, expected_states, advance):
    graph = defaultdict(list)
    rows = [tuple(map(int,l.split())) for l in path.read_text().splitlines()]
    require(len(set(rows))==len(rows)==expected_edges, "Wrong excursion-graph size")
    for u,v,ends,starts,cost in rows:
        require(0 <= cost <= 8, "Invalid excursion arc cost")
        graph[u].append((v,(ends,starts),cost))

    # Seed every physical vertex with empty history. On reading 19 letters,
    # the suffix state is independent of prior history (all words have length <=20).
    states = [(u,()) for u in graph]
    ids = {z:i for i,z in enumerate(states)}
    arcs = defaultdict(list)
    for u,p in states:
        root = ids[u,p]
        for v,letter,cost in graph[u]:
            q = advance(p,letter)
            if q is None:
                continue
            if (v,q) not in ids:
                ids[v,q] = len(states)
                states.append((v,q))
            arcs[root].append((ids[v,q],cost))
    require(len(states)==expected_states,"Wrong avoidance-product size")
    for root in range(len(states)):
        seen = {(root,0)}
        queue = deque(seen)
        while queue:
            u,spent = queue.popleft()
            for v,price in arcs[u]:
                next_state = v,spent+price
                if next_state[1] <= 8 and next_state not in seen:
                    seen.add(next_state)
                    queue.append(next_state)
        require((root,8) not in seen,"Found an avoiding return of cost eight")
    print(f'{path.name}: {len(states)} avoidance states, no closed avoiding walk of cost eight.')

def separated(a,b):
    left, right = a-b,b-a
    return bool(left and right and max(left)<min(right))

def translate(a,shift):
    return frozenset(x+shift for x in a)

def check_tiles():
    data = json.loads((HERE/'compatible_periods.json').read_text())
    require(data['rank']==12,"Wrong rank")
    tiles = []
    start = frozenset(range(12))
    for key,n,score,width in [('first',41,140,19),('second',109,372,20)]:
        require(data[key+'_length']==n,"Wrong tile length")
        states = [frozenset(row) for row in data[key+'_states']]
        require(len(states)==score and states[0]==start,"Wrong tile or cut")
        require(all(len(s)==12 and min(s)>=0 and max(s)<=n+11 for s in states),
                "Tile has an invalid state")
        require(max(max(s)-min(s) for s in states)==width,"Wrong tile width")
        for a,b in zip(states,states[1:]+[translate(start,n)]):
            require(len(a-b)==1 and len(b-a)==1 and max(a-b)<min(b-a),
                    "Invalid affine switch")
        require(all(separated(a,b) for i,a in enumerate(states) for b in states[i+1:]),
                "Failure of ordered separation inside a tile")
        tiles.append((n,states))
    for (s,a),(t,b) in product(tiles,repeat=2):
        shifted = [translate(row,s) for row in b]
        require(all(separated(x,y) for x in a for y in shifted),
                f"Failure of ordered separation between the {s}- and {t}-site tiles")
    print('Both tiles pass internally and at all four ordered junctions. Their widths are 19 and 20.')

def check_wiring109():
    data=json.loads((HERE/'twelve_sets_wiring109.json').read_text())
    n,k,word=data['n'],data['k'],data['adjacent_swaps']
    require((n,k,len(word))==(109,12,5886),"Invalid finite wiring parameters")
    order=list(range(n))
    seen={frozenset(order[:k]),frozenset(order[-k:])}
    for j in word:
        require(1<=j<n and order[j-1]<order[j],"Invalid crossing in reversal wiring")
        order[j-1],order[j]=order[j],order[j-1]
        if j==k:
            seen.add(frozenset(order[:k]))
        if j==n-k:
            seen.add(frozenset(order[-k:]))
    require(order==list(reversed(range(n))) and len(seen)==372,"Invalid 109-site lower witness")
    print('The finite 109-wire reversal gives 372 distinct twelve-sets.')

if __name__=='__main__':
    require(__debug__, "Run without -O, since the signed-bracket checker uses assertions")
    require(len(sys.argv)==3, "Pass the two excursion tables produced by verify_family_graph")
    advance=forbidden_automaton()
    for j,(m,n) in enumerate([(256,424),(248,319)]):
        check_excursion_file(Path(sys.argv[j+1]),m,n,advance)
    check_tiles()
    check_wiring109()
