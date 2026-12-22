# Work log for PC-10097

Junhua Liu · University of Southern California · Prepared with OpenAI Codex (GPT-6)

This summary records the search and verification. No full session transcript is attached.

## Scope and comparison

The [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010097/) asks for exact counts and asymptotics. I checked the [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-10097%22), including [#3431](https://github.com/OpenRSI-Foundation/physics-commons/issues/3431) and [#4013](https://github.com/OpenRSI-Foundation/physics-commons/issues/4013). Both provide certified lower bounds. I checked the [materials for #3431](https://github.com/hmyuuu/OP/blob/e79c0c3cd07a8d20ac2229a33a64bc59085cdaeb/problems/PC-010097-thomson-local-minima/README.md). The [proof in #4013](https://github.com/xiaohuang-6/pc-10097-thomson-certificates/blob/a6e1813fbfd3602d85883ee657c9d0aae87f8078/proof.md) supplies a useful approach to certifying individual basins. [Calef et al.](https://arxiv.org/abs/1504.00637) also treat numerical stability in systems through 180 particles. [Amore et al.](https://arxiv.org/abs/2506.08398) report extensive numerical sampling through 150 charges and at 180. I chose 151 as the next size, 180 for comparison with numerical work and 200 for a larger test. The counts in this package are certified subsets of the landscape at those sizes.

## Search and refinement

1. Used 160 starts at each size with NumPy `default_rng([N, seed])` for seed values 0 through 159. Each start used independent Gaussian triples normalized onto the sphere. The C++ objective also normalizes its arguments and differentiates through that normalization. SciPy L-BFGS-B produced approximate basins. Retaining a candidate only if its floating energy differed from all retained ones by at least $10^{-7}$ left 98, 109 and 155 candidates. This filter can discard distinct solutions.
2. Chose a nearly equatorial second particle, fixed rotations and refined by Newton steps. For the last correction the projected gradient used 150-bit Arb arithmetic and the linear solve used floating point. The centers use integer triples obtained at scale $10^{34}$. No numerical convergence flag is used as a proof.
3. Certified all 362 retained centers with `verify.py` using 128-bit Arb arithmetic. For each input the verifier reconstructs the energy, gradient and Hessian from the integer triples, then checks both the shifted Hessian residual and the energy bin. The certificate data in each line of `centers.jsonl` contain `points`, `seed` and `bin`. The particle count is the length of `points`. The numerical search used separate files per center. The supplied data concatenate these files in order of size and seed, with unchanged integer entries.
4. Rechecked energy and separation independently with `audit.py`. The smallest steps between ordered bin indices at the three sizes are 132576, 1292949 and 151791. Both outputs and negative controls are recorded in `check_output.txt`. During review a separate integer implementation of the gradient and shifted Hessian and a floating-point check retaining the rotational modes were used as diagnostics. The proof here uses the supplied Arb verifier.

## Optional discovery replay

For the deterministic certificate check, follow `README.md`. For a new numerical search in a fresh directory with these source files, use the commands below. Tested software included Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, python-flint 0.9.0 and g++ 14.2.0.

```sh
python3 -m pip install -r requirements.txt scipy==1.17.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -ffast-math -march=native -fPIC -shared coulomb.cpp -o coulomb.so
python3 explore.py basins 160 151 180 200
for n in 151 180 200
do
  python3 refine.py basins "$n" centers
done
python3 collect.py centers regenerated
cat regenerated/*.json > regenerated.jsonl
```

The search was run separately by size. The collection script here accepts an explicit destination and requires that it be new. Different compilers and numerical libraries can change basin discovery. Use the supplied `centers.jsonl` for reproducing the claimed bounds. The verifier needs neither the C++ library nor SciPy.
