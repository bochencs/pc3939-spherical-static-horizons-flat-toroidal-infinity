"""Symbolic geometry checks for the two model metrics and the reflected kernel."""
from itertools import combinations, product
import sympy as s


def zero(expr):
    reduced = s.factor(expr)
    if reduced != 0:
        raise ArithmeticError(reduced)


def christoffel(coords, metric, change=None):
    """Compute Gamma^a_bc or its directional derivative for diagonal metrics."""
    numbers = range(len(coords))
    tensor = {}
    for a, b, c in product(numbers, repeat=3):
        def numerator(g):
            return ((a == b) * 1 * g[a].diff(coords[c])
                    + (a == c) * 1 * g[a].diff(coords[b])
                    - (b == c) * 1 * g[b].diff(coords[a]))
        top = numerator(metric)
        if change is not None:
            top = numerator(change) - top * change[a]/metric[a]
        tensor[a, b, c] = s.factor(top / (2*metric[a]))
    return tensor


def curvature(coords, connection, change=None):
    """Return R^a_bcd or its variation, using antisymmetry in the last pair."""
    numbers = range(len(coords))
    gamma = change if change is not None else connection
    tensor = {}
    for a, b in product(numbers, repeat=2):
        for c, d in combinations(numbers, 2):
            value = gamma[a,d,b].diff(coords[c])-gamma[a,c,b].diff(coords[d])
            for e in numbers:
                value += gamma[a,c,e]*connection[e,d,b] - gamma[a,d,e]*connection[e,c,b]
                if change is not None:
                    value += connection[a,c,e]*gamma[e,d,b] - connection[a,d,e]*gamma[e,c,b]
            tensor[a,b,c,d] = s.factor(value)
            tensor[a,b,d,c] = -tensor[a,b,c,d]
    ricci = s.Matrix(len(coords), len(coords), lambda i,j:
                     s.factor(sum(tensor[a,i,a,j] for a in numbers if a != j)))
    return tensor, ricci


r, phi, z, t, q, m = s.symbols("r phi z t q m", positive=True)
# q = cos(theta), so the unit sphere has diagonal coefficients (1/Q, Q).
Q = 1-q**2
coords = (r, t, q, phi)


def soliton():
    rho = r
    F = rho**2 - 1/rho
    base = (1/F, F, rho**2)
    metric = (*base, rho**2)
    variables = (rho, phi, z, t)
    connection = christoffel(variables, metric)
    riem, ricci = curvature(variables, connection)
    for entry in ricci + 3*s.diag(*metric):
        zero(entry)
    for a, b in combinations(range(4), 2):
        expected = -1 + (1 if (a,b) in ((0,1), (2,3)) else -s.Rational(1,2))/rho**3
        for c, d in combinations(range(4), 2):
            zero(riem[a,b,c,d]/metric[b] - (expected if (a,b)==(c,d) else 0))
    spatial = christoffel(variables[:3], base)
    _, ricci3 = curvature(variables[:3], spatial)
    hess = s.Matrix(3,3,lambda i,j: -spatial[0,i,j])
    for entry in hess - rho*(ricci3+3*s.diag(*base)):
        zero(entry)
    zero((s.diag(*base).inv()*hess).trace()-3*rho)
    zero(F.diff(rho).subs(rho,1) - 3)
    print("Soliton: Ricci and curvature operator, static Hessian and Laplacian, disk period.")


def schwarzschild():
    f = 1-2*m/r
    metric = (1/f, f, r**2/Q, r**2*Q)
    _, ricci = curvature(coords, christoffel(coords, metric))
    for entry in ricci:
        zero(entry)
    zero(f.diff(r).subs(r,2*m)/2 - 1/(4*m))
    F, psi = (s.Function(name)(r) for name in ("F", "psi"))
    radial = (1/F, F*s.exp(2*psi), r**2/Q, r**2*Q)
    _, Ric = curvature(coords, christoffel(coords, radial))
    zero(Ric[0,0]/radial[0] - Ric[1,1]/radial[1] - 2*F*psi.diff(r)/r)
    zero(Q*Ric[2,2] - (1-F-r*F.diff(r)-r*F*psi.diff(r)))
    c, slope = s.symbols("c slope")
    alpha = -c+slope*(r-2)
    f = 1-2/r
    zero(s.cancel((c/r+alpha*f.diff(r))/f).subs(r,2)-slope-c/2)
    print("Schwarzschild: Ricci, polar normalization, degree-zero equations and pole limit.")


def angular_modes():
    A, B, H = (s.Function(name)(r) for name in ("A", "B", "H"))
    Y = s.Function("Y")(q)
    f = 1-2/r
    metric = (1/f, f, r**2/Q, r**2*Q)
    variation = tuple(g*h*Y for g,h in zip(metric,(B,A,H,H)))
    _, dric = curvature(coords, christoffel(coords, metric), christoffel(coords, metric, variation))
    zero(Q*dric[2,2] - dric[3,3]/Q + (A+B)*Q*Y.diff(q,2)/2)
    codazzi = (A+H).diff(r)-B*(f.diff(r)/(2*f)+1/r)-A*(1/r-f.diff(r)/(2*f))
    zero(2*dric[0,2] + codazzi*Y.diff(q))
    radial_flux = (r**2*f*A.diff(r)+r**2*f.diff(r)*(H+(A-B)/2)).diff(r)
    zero(-2*r**2*dric[1,1]/f - radial_flux*Y - A*(Q*Y.diff(q)).diff(q))
    residual = radial_flux - 2*codazzi
    zero(residual.subs(B,-A).doit() - (r**2*f*A.diff(r)).diff(r)+4*A/(r**2*f))
    print("All angular degrees: trace-free, radial-angular and time Ricci variations, scalar ODE.")


if __name__ == "__main__":
    soliton()
    schwarzschild()
    angular_modes()
