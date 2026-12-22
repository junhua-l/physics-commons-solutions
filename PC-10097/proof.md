# Certified Thomson minima at 151, 180 and 200 charges

Junhua Liu · University of Southern California

Prepared with OpenAI Codex (GPT-6)

**Partial result for [PC-10097](https://openrsi.foundation/openrsi-physics/commons/p/PC-010097/).** For unit charges on the unit sphere with energy $E=\sum_{i<j}|x_i-x_j|^{-1}$, let $M(N)$ count the connected components of the local minimizers modulo $O(3)$ and relabeling. We obtain

$$
 M(151)\ge 98,\qquad M(180)\ge 109,\qquad M(200)\ge 155.
$$

Each of the 362 records in `centers.jsonl` describes a ball containing one isolated minimum modulo rotations. At each size, disjoint energy intervals separate the resulting minima even after reflections and permutations. These lower bounds leave open the exact counts, exhaustiveness of numerical catalogues and asymptotic growth.

[Submission #3431](https://github.com/OpenRSI-Foundation/physics-commons/issues/3431) certified examples up to 100 charges. [#4013](https://github.com/OpenRSI-Foundation/physics-commons/issues/4013) treated six other sizes and radial perturbations. We use the idea of proving strong convexity on a rotation slice from [that proof](https://github.com/xiaohuang-6/pc-10097-thomson-certificates/blob/a6e1813fbfd3602d85883ee657c9d0aae87f8078/proof.md), with a different chart, explicit derivative estimates and newly generated centers. [Calef, Griffiths and Schulz](https://arxiv.org/abs/1504.00637) studied stable configurations through 180, including the Coulomb case. [Amore et al.](https://arxiv.org/abs/2506.08398) report large numerical searches through 150 and also at 180. The contribution here is a set of rigorous finite lower bounds. We make no claim of finding more states than earlier numerical searches.

## 1. From integer triples to a local problem

Number particles from zero. Each center $p_i$ is the exact unit vector obtained by normalizing the corresponding nonzero integer triple. Fix $p_0$ at the north pole and put $p_1$ in the $xz$ plane with positive first coordinate. We check $p_{1x}>1/2$. For a nearby pair the first vector determines the north axis and the normalized projection of the second onto its orthogonal plane determines the positive $x$ axis. Their cross product determines the remaining axis. This fixes a unique proper rotation smoothly.

Let $U_0$ have no columns and $U_1$ have the single column $(p_{1z},0,-p_{1x})^T$. For each other $i$ choose a coordinate vector $e$ with smallest $|e\cdot p_i|$, set $v=(e\times p_i)/|e\times p_i|$ and take the columns $v,p_i\times v$. In this slice use

$$
 x_i(u_i)=\frac{p_i+U_i u_i}{\sqrt{1+|u_i|^2}},
 \qquad f(u)=E(x(u)),\qquad u\in\mathbb R^{2N-3}.
$$

This is a smooth local chart, with inverse $U_i^T x_i/(p_i^T x_i)$ on the indicated hemispheres. Work on the closed ball $|u|\le\rho=10^{-14}$.

## 2. Checks at the center

For one pair set $d=p_i-p_j$, $w=1/|d|$, $D_i=U_i^T d$ and $D_j=U_j^T d$. The same orientation of $d$ is used for both vectors. Its contributions to $g=\nabla f(0)$ and $H=\nabla^2 f(0)$ are

$$
\begin{aligned}
 g_i&=-w^3D_i, &g_j&=w^3D_j,\\
 H_{tt}&=3w^5D_tD_t^T+(w/2-w^3)I &&(t=i,j),\\
 H_{ij}&=w^3U_i^TU_j-3w^5 D_iD_j^T,\qquad &H_{ji}&=H_{ij}^T .
\end{aligned}
$$

Indeed the first two derivatives of $x_i$ at zero are $U_i$ and $(a,b)\mapsto-p_i(a\cdot b)$. The curvature term uses $p_i\cdot d=-p_j\cdot d=|d|^2/2$.

`verify.py` evaluates these expressions with 128-bit Arb real balls. It checks every pair distance exceeds $1/6$, $|g|^2<10^{-42}$ and

$$
 \|H-2\cdot10^{-5}I-LL^T\|_F^2<10^{-10}.
$$

NumPy suggests $L$ by a floating-point Cholesky factorization. The verifier takes those finite entries back into Arb and checks the full matrix residual. Any $L$ passing this check works, since $LL^T$ is positive semidefinite and the operator norm is bounded by the Frobenius norm. Hence $\lambda_{\min}(H)>10^{-5}$.

## 3. Extending positivity to the whole ball

For $h(y)=|y|^{-1}$ the first three derivative norms are bounded by $|y|^{-2},4|y|^{-3},24|y|^{-4}$. Differentiating $(y\cdot y)^{-1/2}$ gives coefficients of absolute sizes $1$, then $1+3$, then $3+3+3+15$. For $y\mapsto y h(y)$ with $|y|\ge1$, the first derivative is an orthogonal projection divided by $|y|$. The product rule bounds the next two derivative norms by $6$ and $36$. These estimates apply in our chart because $|p_i+U_i u_i|\ge1$.

All pair distances stay above $1/6-2\rho>1/7$. Along a unit line in parameter space write $a_i$ for the norm of its $i$th velocity block and $b=a_i+a_j$. The first three derivatives of $x_i-x_j$ have norms at most $b,6b^2,36b^3$. The third derivative of a pair energy is thus bounded in absolute value by

$$
 (24\cdot7^4+72\cdot7^3+36\cdot7^2)b^3.
$$

Since $\sum_{i<j}(a_i+a_j)^3\le4(N-1)\sum_i a_i^3\le4(N-1)$, the third derivative of $f$ along any unit line is bounded by $66{,}930{,}864<10^8$. For a symmetric trilinear form $T$, let $P(v)=T(v,v,v)$. For unit $v_1,v_2,v_3$,

$$
 T(v_1,v_2,v_3)=\frac{1}{48}\sum_{\epsilon\in\{-1,1\}^3}
 \epsilon_1\epsilon_2\epsilon_3\,P\left(\sum_i\epsilon_i v_i\right).
$$

Thus the mixed bound loses at most a factor $8\cdot 3^3/48=4.5$. Integration along the line from zero to $u$ bounds the Hessian change in operator norm by $4.5\cdot10^8\rho$. Throughout the ball the least eigenvalue exceeds $5\cdot10^{-6}$.

## 4. Counting the minima

On the boundary, strong convexity gives

$$
 f(u)-f(0)\ge-|g|\rho+\tfrac12(5\cdot10^{-6})\rho^2>0.
$$

The minimum on the closed ball lies in its interior. Strong convexity makes it the unique critical point there, so it is an isolated strict local minimum in the slice. Its energy $E_*$ satisfies $f(0)-10^{-35}<E_*\le f(0)$ by the tangent lower bound. For each stored integer `bin` $=k$, Arb checks

$$
 k<10^{10}\big(f(0)-10^{-30}\big),\qquad 10^{10}f(0)<k+1 .
$$

Thus $E_*$ belongs to the open interval $(k,k+1)10^{-10}$. At each $N$ the verifier rejects repeated bins and requires the stated number of witnesses. Reflections and permutations form a finite residual action on rotation classes. A union of the finitely many translates of an isolating neighborhood isolates the corresponding quotient point among local minima. The quotient is Hausdorff, so each such isolated point forms a connected component. Energy is invariant under the full action, so different bins certify different components.

## 5. Independent energy check

The independent integer audit (`audit.py`) rounds normalized coordinates toward zero at scale $B=10^{28}$ using integer square roots. If $d$ is the floored scaled distance between those rounded points, the true center distance lies between $(d-4)/B$ and $(d+5)/B$ since $2\sqrt3<4$. Outward integer divisions enclose each reciprocal. Subtracting another $1/B$ from the total lower endpoint covers the descent to the minimum. This audit checks the energy bins and separation only. The Hessian and existence checks use the Arb verifier.
