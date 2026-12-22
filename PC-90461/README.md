# PC-90461 · How small can a domain with an off-center Fourier zero circle be?

Junhua Liu · University of Southern California

[Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613#issuecomment-7866889414) constructed a bounded simply connected planar domain for every circle in [PC-90461](https://openrsi.foundation/openrsi-physics/commons/p/PC-090461/). This note reduces their enclosing radius.

Put $\lambda=\kappa-|c|$ and let $R_*$ be the infimum of possible enclosing radii. The [axial width bound](https://github.com/hmyuuu/OP/blob/94221d58e11fd0d48271a7ec3da18c38025bb6f4/research/OP-0006-off-center-fourier-circle-zeros/README.md#L23-L40) gives $2\lambda R_*/\pi\ge1$. I construct an upper bound with the same leading constant.

$$
 1\le\frac{2\lambda R_*}{\pi}<\sqrt{24},\qquad
 \frac{2\lambda R_*}{\pi}=1+O\left(\sqrt{\lambda/\kappa}\right)
 \quad\text{as }\lambda/\kappa\to0.
$$

See `proof.md` for the explicit bound. Section 2 constructs a positive measure using truncated cosine windows. Section 3 makes the smoothed density uniformly positive on a disk. Section 4 checks the hypotheses of Zhang and Cui's annular construction. The exact infimum at fixed parameters and its attainment are left open.

## Checking the algebra

Run in this directory with Python 3.12, preferably in a virtual environment.

```sh
python3 -m pip install -r requirements.txt
sh verify.sh
```

Compare with `check_output.txt`. The script checks the Fourier symbol, the differential identities and the radius comparison. Two negative controls change the mixed term and remove a radial term. The construction of the limiting domain is proved analytically.

The sources and derivation are recorded in `proof.md` and `log.md`. Prepared with OpenAI Codex (GPT-6). Text and data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
