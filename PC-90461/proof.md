# Asymptotically sharp radii for off-center Fourier zero circles

Junhua Liu · University of Southern California

Prepared with OpenAI Codex (GPT-6)

**Quantitative extension for [PC-90461](https://openrsi.foundation/openrsi-physics/commons/p/PC-090461/).** Let $a=|c|$ with $0<a<\kappa$, let $\lambda=\kappa-a$ and put $\varepsilon=\lambda/\kappa$. Write $R_*(a,\kappa)$ for the infimum of radii of disks containing a nonempty bounded simply connected planar open set $D$ such that

$$
 F_D(z)=\int_D e^{ix\cdot z}\,dx=0
 \quad\text{whenever}\quad (z-c)\cdot(z-c)=\kappa^2,\qquad z\in\mathbb C^2 .
$$

The dot product is bilinear. Translations preserve the zeros and rotations let us take $c=(a,0)$. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613#issuecomment-7866889414) answered the existence question affirmatively. Their [Theorem 1](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/question.tex) gives the radius $16\kappa^2/(\kappa^2-a^2)^{3/2}$. We improve the radius bound by replacing the initial density in their construction.

## 1. Bounds and leading constant

Set $t=\sqrt{\varepsilon}/(1+\sqrt{\varepsilon})$. We prove

$$
 \boxed{\displaystyle
 1\ \le\ \frac{2\lambda R_*(a,\kappa)}{\pi}
 \ \le\ \sqrt{\left(\frac{1}{1-t}+\frac{\varepsilon}{2-(1+t)\varepsilon}\right)^2
           +\frac{4\varepsilon}{t}}\ <\ \sqrt{24}.} \tag{1}
$$

In particular as $a/\kappa\to1^-$,

$$
 R_*(a,\kappa)=\frac{\pi}{2(\kappa-a)}
 \left(1+O\left(\sqrt{(\kappa-a)/\kappa}\right)\right).
$$

The lower bound is the axial case of [Yu’s width test](https://github.com/hmyuuu/OP/blob/94221d58e11fd0d48271a7ec3da18c38025bb6f4/research/OP-0006-off-center-fourier-circle-zeros/README.md#L23-L40), which uses the single-frequency projection argument of [Hovsepyan and Vogelius, p. 12](https://arxiv.org/pdf/2509.19716v1#page=12). We include the short argument to fix the normalization. Center the enclosing disk at zero. The real point $(-\lambda,0)$ belongs to the circle. If $\lambda R\le\pi/2$, the real part of the integrand there is positive almost everywhere in the disk. Its integral over $D$ cannot vanish. Taking the infimum gives the stated non-strict lower bound. In the perpendicular direction, Yu’s second test gives $R_*\ge\pi/\sqrt{\kappa^2-a^2}$, which is stronger when $a/\kappa<3/5$. The axial bound controls the regime $a/\kappa\to1^-$.

For the last inequality in (1), $0<t<1/2$, each term in parentheses is at most $1/(1-t)<2$, and $4\varepsilon/t=4\sqrt{\varepsilon}(1+\sqrt{\varepsilon})<8$. The expression under the root tends to one with error $O(\sqrt{\varepsilon})$. The uniform upper bound $\pi\sqrt6/\lambda$ is strictly smaller than the previous construction radius throughout the range, since

$$
 \lambda\,\frac{16\kappa^2}{(\kappa^2-a^2)^{3/2}}
 =\frac{16}{\sqrt{\varepsilon(2-\varepsilon)^3}}
 \ge \frac{64}{3\sqrt3}>\pi\sqrt6 .
$$

The maximum of $\varepsilon(2-\varepsilon)^3$ occurs at $\varepsilon=1/2$.

**Strategy.** We first put a nonnegative measure with the prescribed Fourier zeros into a thin rectangle. A small correction then gives a density bounded away from zero on a disk containing that rectangle. This supplies the input for Zhang and Cui's conversion to an indicator. The disk can be arbitrarily close to the rectangle's circumdisk.

## 2. A positive measure in a rectangle

Put $r^2=\kappa^2-a^2$. Use the operator from [Zhang and Cui, Section 2](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/seed.tex) in physical coordinates,

$$
 L=(\Delta+r^2)^2+4a^2\partial_x^2 .
$$

For a compactly supported distribution $u$, the transform of $Lu$ is the transform of $u$ times $(r^2-z\cdot z)^2-4a^2z_1^2$. This polynomial vanishes on both shifted complex circles. The pairing with exponentials is valid by inserting a cutoff equal to one near the support.

For $b>0$ use the cosine window $w_b(x)=\cos(bx)$ for $|x|\le\pi/(2b)$ and zero outside. In distributions,

$$
 (\partial_x^2+b^2)w_b=b(\delta_{-\pi/(2b)}+\delta_{\pi/(2b)})=:m_b .
$$

Indeed the function is continuous and its derivative jumps upward by $b$ at each endpoint. Define

$$
 \alpha=(1-t)\lambda,\qquad \beta=\alpha+2a,\qquad
 \gamma=\sqrt{t\kappa\lambda},\qquad
 D_0=r^2-\alpha^2-\gamma^2 .
$$

Then $D_0-2a\alpha=\kappa^2-(a+\alpha)^2-\gamma^2=t\lambda(\kappa-t\lambda)>0$. Take separate one-dimensional convolutions and form the product

$$
 g=w_\alpha*w_\beta,\qquad h=w_\gamma*w_\gamma,\qquad u(x,y)=g(x)h(y).
$$

Write $X=\partial_x^2+\alpha^2$ and $Y=\partial_y^2+\gamma^2$. The key identity is

$$
 \begin{aligned}
 L={}&X(\partial_x^2+\beta^2)+Y^2+2XY\\
 &+2(D_0-2a\alpha)X+2D_0Y+(D_0^2-4a^2\alpha^2)I .
 \end{aligned} \tag{2}
$$

To check it, expand $(X+Y+D_0)^2+4a^2(X-\alpha^2)$ and use $\beta^2-\alpha^2=4a\alpha+4a^2$.

Every term of (2) applied to $u$ is a nonnegative finite measure. In fact $Xg=m_\alpha*w_\beta$ and $X(\partial_x^2+\beta^2)g=m_\alpha*m_\beta$. Likewise $Yh=m_\gamma*w_\gamma$ and $Y^2h=m_\gamma*m_\gamma$. The mixed term is twice the tensor product $(Xg)\otimes(Yh)$. All scalar coefficients are positive. In particular $\mu=Lu$ dominates a positive multiple of $g(x)h(y)\,dx\,dy$, whose continuous density is positive near the origin.

The support is contained in the rectangle with half-sides

$$
 U=\frac{\pi}{2}\left(\frac1\alpha+\frac1\beta\right),
 \qquad V=\frac{\pi}{\gamma}.
$$

Set $R_0=\sqrt{U^2+V^2}$. Substitution gives exactly the upper expression in (1) for $2\lambda R_0/\pi$.

## 3. Filling a disk while retaining the zeros

Fix any $R>R_0$. Convolve $\mu$ with a nonnegative smooth mollifier of integral one, positive near the origin and supported in a disk of radius less than $R-R_0$. The resulting smooth function $f$ is supported inside the disk $B_R$, has both Fourier zero circles and is nonnegative everywhere. There exist $d\in(0,R)$ and $b_0>0$ with $f\ge b_0$ on $|x|\le d$. Here $x=(x_1,x_2)$ and the distinguished axis is $x_1$.

For $s=R^2-|x|^2$ let $H(s)=(\max(s,0))^4 e^{Ms}$ and $W(x)=H(s)$. Its derivatives through order three vanish at the boundary, so $LW$ is a bounded function with no boundary distribution. Writing $\rho=|x|$, differentiation inside the disk gives

$$
 \begin{aligned}
 LW={}&16\rho^4 H^{(4)}-64\rho^2 H^{(3)}
 +(32+8r^2\rho^2+16a^2 x_1^2)H''\\
 &-8\kappa^2 H'+r^4 H .
 \end{aligned} \tag{3}
$$

Indeed $\Delta W=4\rho^2 H''-4H'$ and $\partial_1^2 W=4x_1^2H''-2H'$. For positive $s$, $H^{(j+1)}\ge M H^{(j)}\ge0$ for $0\le j\le3$ by the product rule. Also $H^{(4)}\ge24$. Choose $M>0$ so large that

$$
 16d^4-64R^2/M-8\kappa^2/M^3>0 .
$$

By (3) this bracket times $H^{(4)}$ is a uniform positive lower bound for $LW$ on $d\le\rho<R$. On $\rho\le d$ the possible negative part is bounded. Take $0<\eta<b_0/[2(1+\|LW\|_\infty)]$. The sum $f+\eta LW$ is at least $b_0/2$ in the inner disk, and at least $24\eta$ times the positive bracket in the outer annulus. Hence $f+\eta LW$ is bounded above and uniformly positive almost everywhere throughout the disk. It vanishes almost everywhere off the disk and its transform retains the two circles by the symbol identity. Scaling by a positive constant puts it between some $\delta>0$ and $1/2$ on $B_R$.

## 4. From the density to an open set

Use the fixed [Zhang–Cui construction, Sections 3–7](https://github.com/DelicateNorman/off-center-fourier-circles/tree/e5d2763b5bddad367551f8e47b92eabb651d9884). To specify the dependency, scale the density by evaluating it at $Rx$ on the unit disk. Its zero circles now have centers $\pm Rc$ and radius $R\kappa$. The [local inverse](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/kernel.tex) and [transfer lemma](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/transfer.tex) work at these fixed frequencies. In their notation $K=R\kappa$, $P=Ra$ and $A=K^2-P^2=R^2r^2$. The special choice $A=256(1+B)^2$ in their Section 2 supplies their initial positive density. From Section 3 onward, the inverse and transfer arguments use only the fixed frequencies and the positive density margin, which we have supplied separately.

More explicitly, their [annular iteration](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/construction.tex) freezes successive annuli ending at radii $1-2^{-j}$. Matching the mass in each fine cell permits an error correction of sup norm at most $\delta/2$ supported strictly inside the next annulus, preserving both zero circles. Each new annulus thus has the required slack on both sides before rounding. Their [nested channels](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/geometry.tex) and [limit argument](https://github.com/DelicateNorman/off-center-fourier-circles/blob/e5d2763b5bddad367551f8e47b92eabb651d9884/conclusion.tex) give a nonempty simply connected regular open set with null boundary. The indicators on the frozen annuli determine the limit in $L^1$, which preserves the zeros at every fixed complex frequency on this bounded support.

Scaling the set back gives a witness in $B_R$. Since every $R>R_0$ works, $R_*\le R_0$. This proves (1). We do not claim attainment of the infimum, its exact value at fixed parameters, or a Lipschitz example.

## Reproduction and scope

The proof is analytic. With Python 3.12 and SymPy 1.14.0 installed, run `python3 -I verify.py` to check the polynomial identities in (2) and (3), the parameter relations and radius comparisons using exact arithmetic. See `check_output.txt` and `log.md`. The script does not implement the infinite annular construction.

The original question is [Hovsepyan and Vogelius, Eq. (2.1)](https://arxiv.org/abs/2610.30329v1). See also [Yu's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613) and [Titov's projection and cap restrictions](https://github.com/OpenRSI-Foundation/physics-commons/issues/4186). The result here improves the constructive upper bound for a prescribed circle. It uses Zhang and Cui's existence argument as cited above.
