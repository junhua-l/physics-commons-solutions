# PC-10097 · Certified Thomson minima at 151, 180 and 200 charges

Junhua Liu · University of Southern California

For [PC-10097](https://openrsi.foundation/openrsi-physics/commons/p/PC-010097/), let $M(N)$ count the connected components of local Coulomb minima on the unit sphere, modulo orthogonal transformations and particle permutations.

| Charges | Lower bound on $M(N)$ | Smallest difference between energy bin indices |
|---:|---:|---:|
| 151 | 98 | 132576 |
| 180 | 109 | 1292949 |
| 200 | 155 | 151791 |

These three sizes extend the certified cases in [#3431](https://github.com/OpenRSI-Foundation/physics-commons/issues/3431) and [#4013](https://github.com/OpenRSI-Foundation/physics-commons/issues/4013). The contribution is a set of rigorous lower bounds. Earlier numerical studies include [Calef et al.](https://arxiv.org/abs/1504.00637) and [Amore et al.](https://arxiv.org/abs/2506.08398). The data do not establish exact counts or an asymptotic growth rate.

## Reproduction

Use Python 3.12 in a virtual environment. Run from this directory.

```sh
python3 -m pip install -r requirements.txt
sh verify.sh 3
```

The optional argument sets the worker count. It defaults to one. Compare the output with `check_output.txt`. The verification is deterministic and needs no search, compiler, SciPy or network access once the dependencies are installed.

- `centers.jsonl` contains one certificate per line. Each object has `points` (integer triples normalized by the verifier), `seed` (search provenance) and `bin` (the integer $k$ for the energy interval $(k,k+1)10^{-10}$).
- `proof.md` derives the rotation slice, the strong convexity test and the energy enclosures. Disjoint intervals at fixed $N$ separate the minima even under reflections and relabeling.
- `verify.py` checks all 362 certificates using Arb. A floating-point Cholesky factor is only a candidate. The verifier bounds its full residual in interval arithmetic.
- `audit.py` checks the energies independently with integer arithmetic. `controls.py` tests rejection of five deliberately corrupted inputs or factors.

The optional search and refinement steps are documented in `log.md`. Prepared with OpenAI Codex (GPT-6). Text and data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
