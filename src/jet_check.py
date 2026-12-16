"""Exact harmonic-gauge polynomial lifting in flat signature (+---)."""

import sympy as sp


COORDS = t, x, y, z = sp.symbols("t x y z", real=True)
SPACE = COORDS[1:]
ETA = sp.diag(1, -1, -1, -1)


def source():
    """Stress increment from adding (t+z) d(t+z) wedge dx to a constant field."""
    F0 = sp.Matrix([[0, 1, 2, 3], [-1, 0, 4, 5], [-2, -4, 0, 6], [-3, -5, -6, 0]])
    k, e = sp.Matrix([1, 0, 0, 1]), sp.Matrix([0, 1, 0, 0])

    def stress(F):
        square = F * ETA * F.T
        return -square + ETA * sp.trace(ETA * square) / 4

    return (stress(F0 + (t + z) * (k * e.T - e * k.T)) - stress(F0)).expand()


def divergence(H):
    return sp.Matrix(
        [
            sum(ETA[a, a] * H[a, b].diff(q) for a, q in enumerate(COORDS))
            for b in range(4)
        ]
    ).expand()


def box(H):
    return (H.diff(t, 2) - H.diff(x, 2) - H.diff(y, 2) - H.diff(z, 2)).expand()


def poisson(poly):
    """Spatial right inverse by double x integration and finite transverse corrections."""
    result = 0
    while poly != 0:
        term = sp.integrate(sp.integrate(poly, (x, 0, x)), (x, 0, x))
        result += term
        poly = -term.diff(y, 2) - term.diff(z, 2)
    return result


def lift(S):
    """Solve for the trace-reversed perturbation by a finite Taylor recurrence."""
    initial = S.subs(t, 0)
    value, slope = sp.zeros(4), sp.zeros(4)
    value[0, 0] = 2 * poisson(initial[0, 0])
    for j, q in enumerate(SPACE, start=1):
        slope[j, j] = -2 * sp.integrate(initial[0, j], (q, 0, q))

    degree = max(sp.Poly(entry, *COORDS).total_degree() for entry in S)
    derivatives = [value, slope]
    for j in range(degree + 1):
        current = derivatives[j]
        laplacian = sum((current.diff(q, 2) for q in SPACE), sp.zeros(4))
        derivatives.append(laplacian - 2 * S.diff(t, j).subs(t, 0))
    return sum(
        (h * t**j / sp.factorial(j) for j, h in enumerate(derivatives)), sp.zeros(4)
    ).expand()


def grades(H):
    return sorted(
        {sum(powers) for h in H if h != 0 for powers in sp.Poly(h, *COORDS).monoms()}
    )


if __name__ == "__main__":
    S = source()
    H = lift(S)
    print("Source degrees", grades(S), "lift degrees", grades(H))
    print("Source divergence", list(divergence(S)))
    print("Gauge residual", list(divergence(H)))
    print("Wave equation residual", (box(H) + 2 * S).expand())
