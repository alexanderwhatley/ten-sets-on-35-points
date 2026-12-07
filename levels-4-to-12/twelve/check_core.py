"""Check the geometric input and the fourteen integer deletion drawings."""
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
SITES = dict(zip("abcdefghijklmn", (35, 36, 37, 38, 40, 41, 42, 44, 47, 48, 49, 50, 51, 53)))
FULL_WORD = (
    "bc ef eg gh fh df bd cf ac ad dg gj cg be ab kl ek de cd "
    "em mn kn gk fg gm km jl ln il hi ij jm ik jk lm"
).split()
SHORT_WORD = (
    "bc ef eg df bd cf ac ad dg gj cg be ab kl ek de cd em mn kn "
    "gk fg gm km jl ln jm jk lm"
).split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def edge_labels(word):
    return [(SITES[a], SITES[b]) for a, b in word]


def check():
    data = json.loads((DATA / "problem.json").read_text())
    labels = data["labels"]
    edges = [tuple(edge) for edge in data["edges"]]
    require(len(set(labels)) == 50 and len(set(edges)) == len(edges) == 165,
            "Unexpected original instance")
    full = edge_labels(FULL_WORD)
    keep = set(SITES.values())
    require([e for e in edges if set(e) <= keep] == full, "Wrong induced word")
    require(not any(set(e) <= keep for e in data["free"]), "Sites can change order")
    require([e for e in FULL_WORD if 'h' not in e and 'i' not in e] == SHORT_WORD,
            "Unexpected twelve-site restriction")
    drawings = json.loads((DATA / "single_site_deletions.json").read_text())
    missing = []
    for drawing in drawings:
        ids, xs, ys = (drawing[name] for name in ("labels", "x", "y"))
        require(len(ids) == len(set(ids)) == len(xs) == len(ys) == 49,
                "Invalid deletion drawing")
        omitted, = set(labels) - set(ids)
        require(ids == [p for p in labels if p != omitted], "Wrong labels or order")
        require(all(type(v) is int for v in xs + ys) and all(a < b for a, b in pairwise(xs)),
                "Invalid horizontal order or noninteger coordinate")
        xy = {p: (x, y) for p, x, y in zip(ids, xs, ys)}
        retained = [e for e in edges if omitted not in e]
        slopes = [Fraction(xy[b][1] - xy[a][1], xy[b][0] - xy[a][0]) for a, b in retained]
        require(all(a < b for a, b in pairwise(slopes)), f"Failed deletion of {omitted}")
        missing.append(omitted)
    require(sorted(missing) == sorted(keep), "Missing single-site certificate")
    return len(missing)


if __name__ == "__main__":
    print(f"Exact slope order in all {check()} integer drawings on 49 sites.")
    print("Verified the induced 35-chord word and its 29-chord restriction.")
