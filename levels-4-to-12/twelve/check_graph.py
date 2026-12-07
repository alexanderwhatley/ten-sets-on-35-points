"""Connect the forbidden order to the two cyclic components of the transfer."""
from array import array
from collections import defaultdict, deque
from itertools import chain
from pathlib import Path
import gzip
import hashlib
import sys

from check_core import DATA, HERE, SITES, FULL_WORD, edge_labels, require

ROOTS = (90486, 3698671)
PHASES = (25, 14)
RANK, PERIOD, LENGTH = 12, 41, 19
N_STATES = 9_679_697


def read_arcs(component):
    lines = (DATA / f"critical{component}.tsv").read_text().splitlines()
    return [tuple(map(int, line.split())) for line in lines]


def phases_and_paths(arcs, root, phase, length):
    graph = defaultdict(list)
    for arc in arcs:
        graph[arc[0]].append(arc)
    require(len(set(arcs)) == len(arcs) == 53 and len(graph) == 47, "Critical graph size")
    phase_of = {root: 0}
    queue = deque([root])
    while queue:
        v = queue.popleft()
        for _, w, _, _ in graph[v]:
            value = (phase_of[v] + 1) % PERIOD
            if w not in phase_of:
                phase_of[w] = value
                queue.append(w)
            require(phase_of[w] == value, "Inconsistent phase")
    require(set(phase_of) == set(graph), "Not every critical state is reachable")
    reverse = defaultdict(set)
    for v, w, _, _ in arcs:
        reverse[w].add(v)
    seen, queue = {root}, deque([root])
    while queue:
        v = queue.popleft()
        for w in reverse[v] - seen:
            seen.add(w)
            queue.append(w)
    require(seen == set(graph), "A critical state cannot reach its root")

    def walks(v, remaining):
        if not remaining:
            yield ()
            return
        for _, w, ends, starts in graph[v]:
            for tail in walks(w, remaining - 1):
                yield ((ends, starts),) + tail
    return set(chain.from_iterable(walks(v, length)
                                   for v in graph if phase_of[v] == phase))


def marked_chords(masks):
    # Each record is [first physical site, second physical site, pending].
    # An unknown origin is to the left of this consecutive block.
    events = [[None, None, True] for _ in range(RANK)]
    for site, (ends, starts) in enumerate(masks):
        pending_indices = [i for i, record in enumerate(events) if record[2]]
        require(len(pending_indices) == RANK, "Incorrect number of pending events")
        rebuilt = []
        previous = 0
        for slot, index in enumerate(pending_indices + [len(events)]):
            finished = events[previous:index]
            rebuilt.extend(finished)
            if starts & (1 << slot):
                require(not finished, "New exchange in an occupied gap")
                rebuilt.append([site, None, True])
            if slot < RANK:
                record = events[index]
                if ends & (1 << slot):
                    record[1], record[2] = site, False
                rebuilt.append(record)
            previous = index + 1
        events = rebuilt
    return [(a, b) for a, b, _ in events if a is not None and b is not None]


def check_local():
    target = tuple((a - 35, b - 35) for a, b in edge_labels(FULL_WORD))
    reflected = tuple((LENGTH - 1 - b, LENGTH - 1 - a) for a, b in reversed(target))
    for comp, order in enumerate((reflected, target)):
        sites = set(chain.from_iterable(order))
        paths = phases_and_paths(read_arcs(comp), ROOTS[comp], PHASES[comp], LENGTH)
        require(len(paths) == 1, "More than one 19-step action word")
        for path in paths:
            internal = tuple(e for e in marked_chords(path) if set(e) <= sites)
            require(internal == order, "The marked chords differ from the forbidden order")
        print(f"Component {comp}: phase {PHASES[comp]}, all 19-step walks have the required 35 marks.")

    # Reconstruct the older, longer cuts separately in each component.
    absolute = tuple(edge_labels(FULL_WORD))
    reflected = tuple((67-b, 67-a) for a,b in reversed(absolute))
    for comp, phase, order in ((0,11,reflected), (1,20,absolute)):
        sites = set(chain.from_iterable(order))
        paths = phases_and_paths(read_arcs(comp), ROOTS[comp], phase, 68)
        require(len(paths) == 100, "Unexpected number of longer cuts")
        for path in paths:
            actual = tuple(edge for edge in marked_chords(path) if set(edge) <= sites)
            require(actual == order, "A longer critical cut is missing the order")
        print(f"Component {comp}: all 100 historical 68-step cuts contain the forbidden order.")


def check_global_input():
    # Any zero-cost cycle is retained by the earlier extraction of all cyclic
    # components with costs at most six. Contract the two listed components
    # in that extraction and verify that the remaining zero-cost graph is a DAG.
    components = [set(read_arcs(i)) for i in (0, 1)]
    collapse = {v: -1-i for i, group in enumerate(components) for v, _, _, _ in group}
    require(len(collapse) == 94, "Overlapping components")
    raw = gzip.decompress((HERE / "transfer" / "potential.bin.gz").read_bytes())
    require(hashlib.sha256(raw).hexdigest() ==
            "d89b5e46bbe7eec052973509b164bbafb9627e6e2e96742f630a8a388b66cc9d",
            "Potential checksum")
    potential = array("H")
    require(potential.itemsize == 2, "16-bit unsigned integers required")
    potential.frombytes(raw)
    if sys.byteorder != "little":
        potential.byteswap()
    require(len(potential) == N_STATES, "Unexpected number of transfer states")
    internal, graph = [set(), set()], defaultdict(set)
    indegree = defaultdict(int)
    count = 0
    with gzip.open(DATA / "rank12_slack6.tsv.gz", "rt") as stream:
        for row in stream:
            src, dst, ends, starts, cost = map(int, row.split())
            require(0 <= cost <= 6 and cost == potential[src] - potential[dst] + 140 - 41*ends.bit_count(),
                    "Invalid stored transition cost")
            count += 1
            if cost:
                continue
            a, b = collapse.get(src, src), collapse.get(dst, dst)
            if a == b and a < 0:
                internal[-1-a].add((src, dst, ends, starts))
            else:
                indegree.setdefault(a, 0)
                if b not in graph[a]:
                    graph[a].add(b)
                    indegree[b] += 1
    require(count == 103765 and internal == components, "Incorrect extraction or internal arcs")
    queue = deque(v for v in indegree if indegree[v] == 0)
    removed = 0
    while queue:
        v = queue.popleft()
        removed += 1
        for w in graph[v]:
            indegree[w] -= 1
            if indegree[w] == 0:
                queue.append(w)
    require(removed == len(indegree), "A zero-cost cycle survives contraction")
    print(f"Checked {count:,} extracted actions and both lists of 53 recurrent zero-cost arcs.")


if __name__ == "__main__":
    check_local()
    check_global_input()
