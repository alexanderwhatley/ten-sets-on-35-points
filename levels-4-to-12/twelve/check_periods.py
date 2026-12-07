"""Verify the periodic lower bounds in both geometric models."""
import json

from check_core import HERE, require
from transfer.verify_periodic_quadratics import verify as verify_straight

SOURCE = HERE / "transfer"


def verify():
    data = json.loads((SOURCE / "rank12_period.json").read_text())
    states = [frozenset(row) for row in data["states"]]
    require(data["period"] == 41 and data["k"] == 12 and len(states) == 140, "Period metadata")
    require(all(len(state) == 12 for state in states) and states[0] == frozenset(range(12)),
            "Invalid state")
    translated = [frozenset(v+41 for v in state) for state in states]
    for earlier, later in zip(states, states[1:] + translated[:1]):
        removed, = earlier - later
        added, = later - earlier
        require(removed < added, "Incorrect exchange direction")
    require(min(map(min,states))+82 > max(map(max,states)), "A later period may overlap")
    for i, earlier in enumerate(states):
        for later in states[i+1:] + translated:
            left, right = earlier - later, later - earlier
            require(left and right and max(left) < min(right), "Separation failure")
    print("Pseudoline construction: 140 exchanges per 41 labels.")
    straight = json.loads((SOURCE / "straight_period17.json").read_text())
    require(straight["rank"] == 12 and len(straight["x"]) == 17 and verify_straight(straight) == 58,
            "Incorrect straight periodic construction")
    print("Straight construction: 58 exchanges per 17 labels.")


if __name__ == "__main__":
    verify()
