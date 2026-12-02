"""Count the ten-sets and triples in the supplied integer configurations."""
import json
from itertools import combinations
from pathlib import Path


def count_points(points, k):
    """Count oriented chords with exactly k - 1 other points to their right."""
    n = len(points)
    assert all(len(p) == 2 and all(type(t) is int for t in p) for p in points)
    assert len({tuple(p) for p in points}) == n
    count = 0
    for i, j in combinations(range(n), 2):
        x, y = points[i]
        u, v = points[j]
        sides = [
            (u - x) * (py - y) - (v - y) * (px - x)
            for t, (px, py) in enumerate(points) if t not in (i, j)
        ]
        assert all(sides), f"Collinear triple on chord {i}, {j}"
        right = sum(side < 0 for side in sides)
        left = n - 2 - right
        count += int(right == k - 1) + int(left == k - 1)
    return count


if __name__ == "__main__":
    points = json.loads(Path(__file__).with_name("full10_straight35.json").read_text())
    assert len(points) == 35 and count_points(points, 10) == 110
    print("35 distinct integer points in general position, exactly 110 ten-sets.")

    triples = json.loads(Path(__file__).with_name("small3_points.json").read_text())
    sizes = (*range(8, 16), 19)
    assert set(triples) == {str(n) for n in sizes}
    for n in sizes:
        points = triples[str(n)]
        assert len(points) == n
        total = count_points(points, 3)
        assert total == 11 * n // 6
        print(f"{n} distinct integer points in general position, exactly {total} triples.")
