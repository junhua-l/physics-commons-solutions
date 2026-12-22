"""Check center energies with integer arithmetic, independent of Arb."""

import itertools
import json
from collections import defaultdict
from math import isqrt
from pathlib import Path

B = 10**28


def require(ok, message):
    if not ok:
        raise ValueError(message)


def energy_bin(data):
    points = []
    for row in data:
        require(len(row) == 3 and all(type(t) is int for t in row), "bad row")
        s = sum(t * t for t in row)
        require(s > 0, "zero point")
        # Each component divided by B differs from the unit vector by < 1/B.
        points.append(tuple((1 if t >= 0 else -1) * isqrt((B * t) ** 2 // s) for t in row))
    lo = hi = 0
    for i, (x, y, z) in enumerate(points):
        for u, v, w in points[:i]:
            # Two endpoint errors total < 2 sqrt(3)/B, plus one floor.
            d = isqrt((x - u) ** 2 + (y - v) ** 2 + (z - w) ** 2)
            require(6 * (d - 4) > B, "small separation")
            lo += B * B // (d + 5)
            hi += B * B // (d - 4) + 1
    # A loss of 1/B also covers the descent proved in the accompanying note.
    k = ((lo - 1) * 10**10) // B
    require((lo - 1) * 10**10 > k * B and hi * 10**10 < (k + 1) * B, "straddled bin")
    return k


if __name__ == "__main__":
    bins = defaultdict(list)
    seeds = set()
    path = Path(__file__).with_name("centers.jsonl")
    for line in path.read_text(encoding="utf-8").splitlines():
        obj = json.loads(line)
        n = len(obj["points"])
        seed = obj["seed"]
        require(
            type(seed) is int and 0 <= seed < 160 and (n, seed) not in seeds,
            "invalid or repeated seed",
        )
        seeds.add((n, seed))
        k = energy_bin(obj["points"])
        require(k == obj["bin"], "wrong energy bin")
        bins[n].append(k)
    require({n: len(v) for n, v in bins.items()} == {151: 98, 180: 109, 200: 155}, "count")
    for n in sorted(bins):
        ordered = sorted(bins[n])
        gap = min(b - a for a, b in itertools.pairwise(ordered))
        require(gap > 0, "duplicate energy")
        print("N =", n, "integer energy checks =", len(ordered), "minimum bin step =", gap)
    print("PASS integer audit")
