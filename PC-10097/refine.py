"""Refine an approximate basin; floats here do not enter the independent proof."""

import json
import sys
from pathlib import Path

import numpy as np
from flint import arb, ctx

ctx.prec = 150
S = 10**34


def rotate(x):
    p = x.copy()
    j = np.argmin(abs(p @ p[0]))
    p[[1, j]] = p[[j, 1]]
    z = p[0]
    y = np.cross(z, p[1])
    y /= np.linalg.norm(y)
    A = np.array([np.cross(y, z), y, z])
    p = p @ A.T
    p[0] = [0, 0, 1]
    p[1, 1] = 0
    return p


def frames(p):
    u = np.cross(np.eye(3)[np.argmin(abs(p), axis=1)], p)
    u[1] = [p[1, 2], 0, -p[1, 0]]
    u /= np.linalg.norm(u, axis=1)[:, None]
    return np.stack([u, np.cross(p, u)], axis=1)


def newton(p):
    n = len(p)
    f = frames(p)
    d = p[:, None, :] - p[None, :, :]
    r2 = (d * d).sum(2)
    np.fill_diagonal(r2, np.inf)
    w = r2**-0.5
    a = w**3
    dot = np.einsum("iab,ijb->ija", f, d)
    g = -(dot * a[:, :, None]).sum(axis=1)
    h = np.einsum("ij,iak,jbk->iajb", a, f, f, optimize=True) + np.einsum(
        "ija,jib,ij->iajb", dot, dot, 3 * w**5, optimize=True
    )
    h[np.arange(n), :, np.arange(n), :] = np.einsum(
        "ija,ijb,ij->iab", dot, dot, 3 * w**5, optimize=True
    ) + (0.5 * w - a).sum(1)[:, None, None] * np.eye(2)
    keep = np.r_[2, 4 : 2 * n]
    return g.ravel()[keep], h.reshape(2 * n, 2 * n)[np.ix_(keep, keep)], f


def unit(v):
    a = sum(t * t for t in v).sqrt()
    return [t / a for t in v]


def generate(x):
    p = rotate(x)
    for _ in range(5):
        g, H, f = newton(p)
        if np.linalg.norm(g) < 2e-11:
            break
        dx = np.linalg.solve(H, -g)
        if np.linalg.norm(dx) > 0.05:
            raise ValueError("not local")
        v = np.insert(dx, 1, 0).reshape(-1, 2)
        p[1:] += np.einsum("ij,ijk->ik", v, f[1:])
        p /= np.linalg.norm(p, axis=1)[:, None]
    if np.linalg.norm(g) > 1e-9:
        raise ValueError("not converged")
    np.linalg.cholesky(H - 0.000021 * np.eye(len(H)))
    q = [unit(list(map(arb, v))) for v in p]
    force = [[arb(0) for k in range(3)] for row in p]
    for i, u in enumerate(q):
        for j in range(i):
            d = [b - a for a, b in zip(u, q[j])]
            r2 = sum(t * t for t in d)
            w = 1 / (r2 * r2.sqrt())
            for k, t in enumerate(d):
                a = t * w
                force[i][k] += a
                force[j][k] -= a
    for i, p0 in enumerate(q):
        proj = sum(t * b for t, b in zip(p0, force[i]))
        force[i] = [a - b * proj for a, b in zip(force[i], p0)]
    coords = [
        float(sum(a * float(b) for a, b in zip(force[i], v)))
        for i in range(1, len(q))
        for v in f[i]
    ][:]
    del coords[1]
    dx = np.linalg.solve(H, -np.array(coords))
    v = np.insert(dx, 1, 0).reshape(-1, 2)
    dp = np.einsum("ij,ijk->ik", v, f[1:])
    for i in range(1, len(q)):
        q[i] = unit([a + float(b) for a, b in zip(q[i], dp[i - 1])])
    return [[int((a * S).mid().floor().unique_fmpz()) for a in row] for row in q]


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    n = int(sys.argv[2])
    output = Path(sys.argv[3])
    output.mkdir(exist_ok=True)
    for f in sorted(folder.glob(f"{n}-*.npy"), key=lambda f: int(f.stem.split("-")[1])):
        dest = output / (f.stem + ".json")
        if dest.exists():
            continue
        try:
            q = generate(np.load(f))
            dest.write_text(json.dumps(q, separators=(",", ":")) + "\n")
        except (ValueError, np.linalg.LinAlgError) as e:
            print(f.name, str(e), flush=True)
