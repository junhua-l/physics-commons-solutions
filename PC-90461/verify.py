"""Exact symbolic checks for the quantitative extension of PC-90461."""

import sympy as s


def zero(expr, label):
    residue = s.cancel(expr)
    if residue != 0:
        raise ArithmeticError((label, residue))


a, k, A, G, P, Q, x, y, z, w = s.symbols("a k A G P Q x y z w")
r2 = k * k - a * a
B = A + 2 * a
D = r2 - A * A - G  # G = gamma squared
X, Y = P + A * A, Q + G  # P and Q denote two commuting second derivatives

zero(
    (r2 - z * z - w * w) ** 2
    - 4 * a * a * z * z
    - (k * k - (z - a) ** 2 - w * w) * (k * k - (z + a) ** 2 - w * w),
    "Fourier symbol",
)
zero(
    (P + Q + r2) ** 2
    + 4 * a * a * P
    - (
        X * (P + B * B)
        + Y**2
        + 2 * X * Y
        + 2 * (D - 2 * a * A) * X
        + 2 * D * Y
        + D**2
        - 4 * a * a * A * A
    ),
    "operator factorization",
)
t = s.Symbol("t")
lam = k - a
zero(
    (D - 2 * a * A).subs({A: (1 - t) * lam, G: t * k * lam}) - t * lam * (k - t * lam),
    "positive slack",
)
print("PASS symbol, operator decomposition and slack")

R = s.Symbol("R")
rho2 = x * x + y * y
arg = R * R - rho2
H = s.Function("H")
W = H(arg)


def laplacian(f):
    return s.diff(f, x, 2) + s.diff(f, y, 2)


def derivative(j):
    v = s.Symbol("v")
    return s.diff(H(v), v, j).subs(v, arg)


direct = (
    laplacian(laplacian(W))
    + 2 * r2 * laplacian(W)
    + r2**2 * W
    + 4 * a * a * s.diff(W, x, 2)
)
formula = (
    16 * rho2**2 * derivative(4)
    - 64 * rho2 * derivative(3)
    + (32 + 8 * r2 * rho2 + 16 * a * a * x * x) * derivative(2)
    - 8 * k * k * derivative(1)
    + r2**2 * W
)


# SymPy may print different dummy derivative names. Convert to common symbols.
def canonical(expr):
    substitutions = {}
    for item in expr.atoms(s.Subs):
        if item.point != (arg,) or not item.expr.is_Derivative:
            raise ValueError(item)
        substitutions[item] = s.Symbol(f"H{item.expr.derivative_count}")
    return expr.xreplace(substitutions)


zero(canonical(direct) - canonical(formula), "radial calculation")
v, m = s.symbols("v m")
polys = [v**4]
for j in range(4):
    deriv = s.diff(polys[-1], v)
    if not all(c >= 0 for c in s.Poly(deriv, v, m).coeffs()):
        raise ArithmeticError("derivative coefficients")
    polys.append(s.expand(m * polys[-1] + deriv))
zero(polys[-1].subs(v, 0) - 24, "fourth derivative at boundary")
print("PASS radial differentiation, coefficient signs and boundary value")

e, b = s.symbols("e b")
scaled_x = (lam / ((1 - t) * lam) + lam / ((1 - t) * lam + 2 * a)).subs(a, k * (1 - e))
scaled_y2 = (4 * lam**2 / (t * k * lam)).subs(a, k * (1 - e))
F = (1 / (1 - t) + e / (2 - (1 + t) * e)) ** 2 + 4 * e / t
zero(scaled_x**2 + scaled_y2 - F, "radius ratio squared")
F0 = s.cancel(F.subs({e: b * b, t: b / (1 + b)}))
zero(F0.subs(b, 0) - 1, "endpoint")
zero(s.diff(F0, b).subs(b, 0) - 6, "linear term in sqrt(epsilon)")
zero(2 - (1 + t) * e - e * (1 - t) - 2 * (1 - e), "horizontal bound")
zero((4 * e / t).subs({e: b * b, t: b / (1 + b)}) - 4 * b * (1 + b), "vertical bound")
zero(
    (lam**2 * (16 * k * k) ** 2 / r2**3).subs(a, k * (1 - e)) - 256 / (e * (2 - e) ** 3),
    "previous bound",
)
f = e * (2 - e) ** 3
zero(s.diff(f, e) - 2 * (1 - 2 * e) * (2 - e) ** 2, "maximum of denominator")
zero(f.subs(e, s.Rational(1, 2)) - s.Rational(27, 16), "maximum value")
if not 64**2 > 27 * 6 * 4**2:  # use pi < 4
    raise ArithmeticError("uniform comparison")
print("PASS radius ratio, expansion and uniform improvement")
# Negative controls for two transcription errors in the proposed formulas.
mutant = (
    X * (P + B * B)
    + Y**2
    - 2 * X * Y
    + 2 * (D - 2 * a * A) * X
    + 2 * D * Y
    + D**2
    - 4 * a * a * A * A
)
if (
    s.expand((P + Q + r2) ** 2 + 4 * a * a * P - mutant) == 0
    or s.expand(canonical(direct) - canonical(formula + 64 * rho2 * derivative(3))) == 0
):
    raise ArithmeticError("negative control failed")
print("PASS negative controls: mixed term sign and omitted radial term")
print("PASS all symbolic checks")
