"""Direct component check of the Ricci variations in inner.md.

Use v = cos(theta). Linearize the Christoffel symbols and contract the
curvature before any gauge substitution or angular eigenfunction identity.
"""

from sympy import Function, S, diff, symbols

t, r, v, phi = coordinates = symbols("t r v phi")
f = 1 - 2/r
s = 1 - v**2
A, B, H, psi, F = (Function(name)(r) for name in ("A", "B", "H", "psi", "F"))
Y = Function("Y")(v)
metric = (f, 1/f, r**2/s, r**2*s)
variation = tuple(metric[i] * a * Y for i, a in enumerate((A, B, H, H)))
indices = range(4)
christoffel = {}
linear = {}
for k in indices:
    for i in indices:
        for j in indices:
            for coefficients, output in ((metric, christoffel), (variation, linear)):
                numerator = (
                    (diff(coefficients[k], coordinates[i]) if j == k else S.Zero)
                    + (diff(coefficients[k], coordinates[j]) if i == k else S.Zero)
                    - (diff(coefficients[i], coordinates[k]) if i == j else S.Zero)
                )
                output[k, i, j] = numerator / (2 * metric[k])
            linear[k, i, j] -= variation[k] * christoffel[k, i, j] / metric[k]


def ricci_variation(i, j):
    result = S.Zero
    for k in indices:
        result += diff(linear[k, i, j], coordinates[k])
        result -= diff(linear[k, i, k], coordinates[j])
        for l in indices:
            result += linear[k, k, l] * christoffel[l, i, j]
            result += christoffel[k, k, l] * linear[l, i, j]
            result -= linear[k, j, l] * christoffel[l, i, k]
            result -= christoffel[k, j, l] * linear[l, i, k]
    return result.expand().cancel()


time, radial, polar, azimuthal = (ricci_variation(i, i) for i in indices)
mixed = ricci_variation(1, 2)
expected_mixed = diff(Y, v) * (
    -diff(A + H, r) + B * (diff(f, r)/(2*f) + 1/r)
    + A * (1/r - diff(f, r)/(2*f))
) / 2
expected_time = -f * (
    diff(r**2*f*diff(A, r) + 2*H + A - B, r) * Y
    + A * diff(s * diff(Y, v), v)
) / (2*r**2)
spherical = {A: F/f + 2*psi, B: -F/f, H: S.Zero, Y: S.One}
checks = {
    "angular trace-free": s*polar - azimuthal/s + (A+B)*s*diff(Y, v, 2)/2,
    "mixed radial-angular": mixed - expected_mixed,
    "time": time - expected_time,
    "radial minus time in degree zero": (
        (f*radial - time/f).subs(spherical).doit() - 2*f*diff(psi, r)/r
    ),
    "angular in degree zero": (
        (s*polar).subs(spherical).doit() + diff(r*F, r) + r*f*diff(psi, r)
    ),
}
for label, difference in checks.items():
    residual = difference.expand().cancel()
    if residual != 0:
        raise AssertionError(f"{label} residual {residual}")
    print(label, "residual", residual)
