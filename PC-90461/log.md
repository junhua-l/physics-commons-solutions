# Work log for PC-90461

Junhua Liu · University of Southern California · Prepared with OpenAI Codex (GPT-6)

This is a summary of the development and checks. No full session transcript is attached.

## Prior work and scope

I read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090461/), [Yu's proposal #3613](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613), [Titov's submission #4186](https://github.com/OpenRSI-Foundation/physics-commons/issues/4186) and its [proof](https://github.com/DTitovAI/physics-commons-research/blob/3a65721f128a103f930af17044742157dcabc8a9/pc-90461-supporting-caps/proof.md). The original Fourier question is in [Hovsepyan and Vogelius](https://arxiv.org/abs/2610.30329v1). I initially explored necessary conditions on the variance of projected area, including NumPy checks of a two-frequency scalar inequality.

A review of the discussion on the proposal identified the [affirmative construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613#issuecomment-7866889414) by Xinglang Zhang and Zhiqing Cui and the [maintainer's acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613#issuecomment-7920141429). Their [supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613#issuecomment-7867074874) concerns the physical setting. I changed the goal to a quantitative improvement of the radius in [their Theorem 1](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/question.tex). The present proof is independent of the preliminary variance calculation.

## Development

1. The lower bound follows from [Yu’s axial width condition](https://github.com/hmyuuu/OP/blob/94221d58e11fd0d48271a7ec3da18c38025bb6f4/research/OP-0006-off-center-fourier-circle-zeros/README.md#L23-L40). See also [Hovsepyan and Vogelius, p. 12](https://arxiv.org/pdf/2509.19716v1#page=12). The original [radial seed](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/seed.tex) has a radius that grows faster as the circle approaches the origin. The remaining [annular construction](https://github.com/DelicateNorman/off-center-fourier-circles/tree/e5d2763b5bddad367551f8e47b92eabb651d9884) needs a density with a positive lower bound on the disk. Its mesh can depend on that lower bound and on the two frequencies.
2. Explored separable compactly supported windows. Convolving two truncated cosines lets the second-order factors act on separate windows. Their derivative jumps give positive measures. The parameter choice in (2) replaces all negative coefficients by a positive slack and leaves a positive continuous component near the origin.
3. The rectangle does not fill a disk. Mollification makes the measure smooth, then a radial fourth power times an exponential supplies a small term whose image under the same operator is positive outside a central disk. Its negative part near the center can be absorbed. This allows the original transfer and connectivity proofs to apply with the improved radius.
4. Compared the scaled radius with the nearest-zero lower bound and the earlier construction. The chosen aspect ratio makes the ratio to the lower bound approach one. No first solution or global priority claim is made.

## Reproduction

Run `python3 -m pip install sympy==1.14.0` followed by `python3 -I verify.py` with a regular Python installation or a virtual environment. Tested with Python 3.12.14 and SymPy 1.14.0. The script checks the Fourier symbol, the operator decomposition, the parameter slack, radial differentiation, the leading term and the uniform comparison. Compare with `check_output.txt`. Positivity of the resulting measure, the disk correction and the use of the earlier construction are mathematical arguments in `proof.md`.

An additional review checked the parameter margins with exact rational arithmetic and computed the six Fourier contributions independently at real and complex arguments. Those examples are diagnostic. The stated result follows from the analytic argument. The verification script also checks that deliberately changing the sign of the mixed term and dropping the third radial derivative break the identities.
