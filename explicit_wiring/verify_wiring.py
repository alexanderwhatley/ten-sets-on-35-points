"""Verify 111 distinct full-turn ten-sets directly from a reduced reversal word."""
import json
from math import comb
from pathlib import Path


def main():
    path = Path(__file__).with_name("ten_sets_wiring35.json")
    data = json.loads(path.read_text())
    n, k = data["n"], data["k"]
    swaps = data["adjacent_swaps_1_based"]
    if (n, k, len(swaps)) != (35, 10, comb(35, 2)):
        raise ValueError("Incorrect problem parameters or word length")

    wires = list(range(n))
    ten_sets = {frozenset(wires[:k]), frozenset(wires[-k:])}
    for position in swaps:
        if not 1 <= position < n:
            raise ValueError("Invalid adjacent-swap position")
        i = position - 1
        a, b = wires[i:i + 2]
        if a >= b:
            raise ValueError("The swap would remove an inversion")
        wires[i:i + 2] = [b, a]
        ten_sets.add(frozenset(wires[:k]))
        ten_sets.add(frozenset(wires[-k:]))

    if wires != list(reversed(range(n))):
        raise ValueError("The word does not reverse all wires")
    scores = (swaps.count(k), swaps.count(n - k), len(ten_sets))
    if scores != (55, 56, 111):
        raise ValueError(f"Unexpected level and distinct-set counts {scores}")
    print("595 swaps reverse all 35 wires; 55 at level 10, 56 at level 25.")
    print("Direct count of distinct top and bottom ten-sets: 111.")


if __name__ == "__main__":
    main()
