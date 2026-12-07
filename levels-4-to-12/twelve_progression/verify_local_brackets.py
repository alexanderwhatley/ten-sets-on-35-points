"""Reconstruct the local exchange data and check a signed Grassmann-Plücker contradiction."""
from collections import Counter
from itertools import combinations


def decode(k, word):
    # Existing arcs have individually unknown earlier origins. Locate a new event
    # between its chronological pending neighbors, retaining every prior local event.
    events = [[None, None, True] for _ in range(k)]
    for v, (ends, starts) in enumerate(word):
        assert 0 <= ends < (1 << k) and 0 <= starts < (1 << (k+1))
        assert ends.bit_count() == starts.bit_count()
        gaps, pending = [[]], []
        for e in events:
            if e[2]:
                pending.append(e)
                gaps.append([])
            else:
                gaps[-1].append(e)
        assert len(pending) == k
        events = []
        for j, old in enumerate(gaps):
            events.extend(old)
            if starts >> j & 1:
                assert not old
                events.append([v, None, True])
            if j < k:
                e = pending[j]
                events.append([e[0], v, False] if ends >> j & 1 else e)
    active, chords = set(), {}
    for u, v, _ in events:
        if u is not None:
            assert u in active
            if v is not None:
                assert (u, v) not in chords
                chords[u,v] = active - {u}
            active.remove(u)
        if v is not None:
            assert v not in active
            active.add(v)
    assert not active
    return chords


def permutation_sign(t):
    return -1 if sum(u > v for i,u in enumerate(t) for v in t[i+1:]) % 2 else 1


def orientation_obstruction(k, record, projected=None):
    word = record['word']
    n = len(word) if projected is None else record['n']
    marked = decode(k, word) if projected is None else projected
    signs = {}
    for u,v,below in record['chords']:
        assert marked[u,v] == set(below)
        for h in range(n):
            if h in (u,v):
                continue
            t = (u,v,h)
            s = (-1 if h in below else 1) * permutation_sign(t)
            key = tuple(sorted(t))
            assert key not in signs or signs[key] == s
            signs[key] = s
    # For x_0 < ... < x_3, the four second divided differences in
    # lexicographic order are monotone. A generic perturbation preserves all
    # required strict chord incidences, so all triple signs may be taken nonzero.
    packets = [tuple(combinations(q,3)) for q in combinations(range(n),4)]
    patterns = {tuple([s]*i + [-s]*(4-i)) for s in (-1,1) for i in range(5)}
    size = -1
    while size != len(signs):
        size = len(signs)
        for packet in packets:
            choices = [p for p in patterns if all(t not in signs or signs[t]==s for t,s in zip(packet,p))]
            assert choices
            for i,t in enumerate(packet):
                forced = {p[i] for p in choices}
                if len(forced)==1:
                    signs[t] = forced.pop()
    core = record['minor']
    assert len(core)==8 and len(set(core))==8 and all(0<=p<n for p in core)
    if 'apex' in record:
        # Here the ninth projective point is a selected ordinary site. Core
        # labels are listed in slope order about it, rather than x order.
        apex = record['apex']
        assert 0<=apex<n and apex not in core
        sites = [*core,apex]
        fixed = {}
        for t in combinations(range(9),3):
            physical = tuple(sites[z] for z in t)
            fixed[t] = permutation_sign(physical)*signs[tuple(sorted(physical))]
    else:
        assert core==sorted(core)
        fixed = {t:signs[tuple(core[z] for z in t)] for t in combinations(range(8),3)}
        # Auxiliary projective point Q=(0,1,0) has [Qij]=x_j-x_i>0.
        fixed.update({(i,j,8):1 for i,j in combinations(range(8),2)})
    def sign(t):
        return fixed[tuple(sorted(t))] * permutation_sign(t)
    powers = Counter()
    for x,a,b,c,d,large,small,weight in record['gp']:
        assert len({x,a,b,c,d})==5 and isinstance(weight,int) and weight>0
        assert large!=small and 0<=large<3 and 0<=small<3
        terms = [((x,a,b),(x,c,d),1),((x,a,c),(x,b,d),-1),((x,a,d),(x,b,c),1)]
        sig = [sign(u)*sign(v)*s for u,v,s in terms]
        assert sig.count(sig[large])==1
        for idx,w in [(large,weight),(small,-weight)]:
            for t in terms[idx][:2]:
                powers[tuple(sorted(t))] += w
    assert powers and not any(powers.values())
    print(f'Word {record["name"]}: {len(word)} actions, {len(record["chords"])} marked chords, '
          f'{84 if "apex" in record else 56} forced signs, {len(record["gp"])} strict bracket comparisons with canceled product')


