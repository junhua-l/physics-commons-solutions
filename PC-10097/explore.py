"""Numerical basin search, separate from the rigorous checks."""

import ctypes as ct
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ptr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
fn = ct.CDLL(str(Path("coulomb.so").resolve())).eval_coulomb
fn.argtypes = [ct.c_int, ptr, ptr]
fn.restype = ct.c_double


def fg(x):
    g = np.empty_like(x)
    return fn(len(x) // 3, x, g), g


def discover(n, seed):
    rng = np.random.default_rng([n, seed])
    x = rng.normal(size=(n, 3))
    x /= np.linalg.norm(x, axis=1)[:, None]
    for scale in (1, 2, 3):
        res = minimize(
            fg,
            x.ravel(),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 2500, "maxcor": 13, "ftol": 1e-16, "gtol": 2e-9},
        )
        x = res.x.reshape(n, 3)
        x /= np.linalg.norm(x, axis=1)[:, None]
        if np.linalg.norm(res.jac) < 1e-4:
            break
    return x, res.fun


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(exist_ok=True)
    for n in map(int, sys.argv[3:]):
        energies = []
        for seed in range(int(sys.argv[2])):
            x, e = discover(n, seed)
            if not any(abs(prev - e) < 1e-7 for prev in energies):
                energies.append(e)
                np.save(out / f"{n}-{seed}.npy", x)
                print(n, seed, e, len(energies), flush=True)
