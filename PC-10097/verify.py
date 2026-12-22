"""Arb certificates for PC-10097. NumPy only suggests a triangular factor."""

import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx


def check(test, why):
    if not test:
        raise ValueError(why)


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def normalize(p):
    norm = dot(p, p).sqrt()
    return tuple(t / norm for t in p)


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y * w - z * v, z * u - x * w, x * v - y * u)


def certify(data):
    ctx.prec = 128
    # Particle 0 fixes the north pole. Particle 1 lies on the positive-x meridian.
    n = len(data)
    check(n in (151, 180, 200), "unsupported size")
    for row in data:
        check(
            len(row) == 3
            and all(type(t) is int and abs(t) <= 10**35 for t in row)
            and any(row),
            "invalid integer triple",
        )
    check(
        data[0][:2] == [0, 0] and data[0][2] > 0 and data[1][0] > 0 and data[1][1] == 0,
        "rotation gauge",
    )
    p = [normalize(tuple(map(arb, row))) for row in data]
    check(p[1][0] > arb(1) / 2, "polar second anchor")
    frames = [[], [(p[1][2], arb(0), -p[1][0])]]
    for q, row in zip(p[2:], data[2:]):
        k = min(range(3), key=lambda i: abs(row[i]))
        v = normalize(cross(tuple(arb(int(i == k)) for i in range(3)), q))
        frames.append([v, cross(q, v)])
    m = 2 * n - 3
    z = arb(0)
    H = [[z] * m for _ in range(m)]
    g = [z] * m
    E = z
    # Accumulate the derivatives of each pair once, as in proof.md, Section 2.
    for i in range(1, n):
        for j in range(i):
            d = tuple(a - b for a, b in zip(p[i], p[j]))
            r2 = dot(d, d)
            check(r2 > arb(1) / 36, "distance")
            w = 1 / r2.sqrt()
            E += w
            w3 = w / r2
            w5 = 3 * w3 / r2
            c = w / 2 - w3
            D = [dot(d, u) for u in frames[i]]
            F = [dot(d, v) for v in frames[j]]
            for t, L, sign in ((i, D, -1), (j, F, 1)):
                h = max(0, 2 * t - 3)
                for a, x in enumerate(L):
                    g[h + a] += sign * w3 * x
                    for b, y in enumerate(L):
                        H[h + a][h + b] += w5 * x * y
                    H[h + a][h + a] += c
            for a, u in enumerate(frames[i]):
                for b, v in enumerate(frames[j]):
                    k, l = max(0, 2 * i - 3) + a, max(0, 2 * j - 3) + b
                    H[k][l] = H[l][k] = w3 * dot(u, v) - w5 * D[a] * F[b]
    check(sum(t * t for t in g) < arb("1e-42"), "gradient norm")
    for i in range(m):
        H[i][i] -= arb(2) / 100000
    # Every floating entry is a proposed exact dyadic number. Only the
    # subsequent interval calculation is used to accept or reject it.
    mid = np.array([[float(v) for v in row] for row in H])
    L = np.linalg.cholesky(mid)
    check(np.isfinite(L).all(), "nonfinite candidate")
    B = arb_mat(L.tolist())
    R = arb_mat(H) - B * B.transpose()
    check(sum(v * v for v in R) < arb("1e-10"), "Cholesky error")
    # Encode the true energy interval by an integer bin at resolution 1e-10.
    k = int((E * 10**10).floor().unique_fmpz())
    check((E - arb("1e-30")) * 10**10 > k and E * 10**10 < k + 1, "energy bin")
    return k


def verify_record(line):
    obj = json.loads(line)
    points = obj["points"]
    k = certify(points)
    check(type(obj["bin"]) is int and k == obj["bin"], "wrong energy bin")
    return len(points), k


def main():
    from argparse import ArgumentParser
    from concurrent.futures import ProcessPoolExecutor

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("workers", type=int, default=1, nargs="?")
    parser.add_argument(
        "--data", type=Path, default=Path(__file__).with_name("centers.jsonl")
    )
    args = parser.parse_args()
    expected = {151: 98, 180: 109, 200: 155}
    count = {n: set() for n in expected}
    with (
        args.data.open(encoding="utf-8") as records,
        ProcessPoolExecutor(max_workers=args.workers) as pool,
    ):
        for n, k in pool.map(verify_record, records):
            check(k not in count[n], f"duplicate energy bin at N={n}")
            count[n].add(k)
    check(
        {n: len(v) for n, v in count.items()} == expected, "missing or extra certificates"
    )
    for n, bins in count.items():
        print(
            "N =",
            n,
            "certified distinct minima >=",
            len(bins),
            "smallest bin =",
            min(bins),
            "largest bin =",
            max(bins),
        )
    print("PASS", sum(map(len, count.values())), "certificates")


if __name__ == "__main__":
    main()
