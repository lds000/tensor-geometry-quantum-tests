"""Exact coordinate checks on two metrics with signature +--- (and +----).

R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + quadratic terms.
All checks are identities in the coordinates, not evaluations at one point.
"""

import sympy as sp


def ricci(g, coords):
    """Compute the Levi-Civita connection and contract R^a_bad directly."""
    n = len(coords)
    inv = g.inv()
    dims = range(n)

    def christoffel(a, b, c):
        value = sum(
            inv[a, j]
            * (
                g[j, c].diff(coords[b])
                + g[j, b].diff(coords[c])
                - g[b, c].diff(coords[j])
            )
            for j in dims
        )
        return sp.expand(value / 2)

    gamma = [sp.Matrix(n, n, lambda b, c: christoffel(a, b, c)) for a in dims]
    trace = [sum(gamma[a][a, b] for a in dims) for b in dims]

    def component(b, d):
        value = sum(
            gamma[a][d, b].diff(coords[a])
            + trace[a] * gamma[a][d, b]
            - sum(gamma[a][d, j] * gamma[j][a, b] for j in dims)
            for a in dims
        )
        return sp.factor(value - trace[b].diff(coords[d]))

    return sp.Matrix(n, n, component)


def divergence(g, coords, F):
    """Compute the upper-index divergence of an antisymmetric two-form."""
    volume = sp.sqrt(abs(g.det()))
    densitized = volume * g.inv() * F * g.inv()
    return sp.Matrix(
        [
            sp.simplify(
                sum(densitized[a, b].diff(x) for a, x in enumerate(coords)) / volume
            )
            for b in range(len(coords))
        ]
    )


def pp_wave():
    """Null Maxwell stress on the open set x^2+y^2 > 0, with assigned J = 0."""
    coords = u, v, x, y = sp.symbols("u v x y", real=True)
    kappa, B, gY = sp.symbols("kappa B g_Y", positive=True)
    radius = sp.sqrt(x * x + y * y)
    g = sp.diag(0, 0, -1, -1)
    g[0, 1] = g[1, 0] = 1
    g[0, 0] = kappa * B**2 * radius**2 / (2 * gY**2)
    du = sp.Matrix([1, 0, 0, 0])
    dr = sp.Matrix([radius.diff(q) for q in coords])
    F = B * (du * dr.T - dr * du.T)
    ric = ricci(g, coords)
    G = ric - g * sp.trace(g.inv() * ric) / 2
    square = F * g.inv() * F.T
    t = (-square + g * sp.trace(g.inv() * square) / 4).applyfunc(sp.simplify)
    div = divergence(g, coords, F)
    return G, kappa * t / gY**2, div, (F * div).applyfunc(sp.simplify)


def circle():
    """Compute Ricci in coordinates, then change basis to the horizontal frame."""
    coords = t, x, y, z, theta = sp.symbols("t x y z theta", real=True)
    L = sp.Symbol("L", positive=True)
    base = coords[:4]
    eta = sp.diag(1, -1, -1, -1)
    A = sp.Matrix([x**2 / 2, 0, x**2 + y * z, x])
    omega = A.col_join(sp.Matrix([1]))
    g = sp.diag(eta, 0) - L**2 * omega * omega.T
    frame = sp.eye(5)
    frame[4, :4] = -A.T
    frame[4, 4] = 1 / L
    actual = (frame.T * ricci(g, coords) * frame).applyfunc(sp.factor)

    # Compare with the proposed formula. Ricci of the flat base is zero.
    F = A.jacobian(base).T - A.jacobian(base)
    square = F * eta.inv() * F.T
    invariant = sp.factor(sp.trace(eta.inv() * square))
    div_lower = eta * divergence(eta, base, F)
    expected = sp.zeros(5)
    expected[:4, :4] = L**2 * square / 2
    expected[:4, 4] = L * div_lower / 2
    expected[4, :4] = L * div_lower.T / 2
    expected[4, 4] = L**2 * invariant / 4
    return actual, expected, invariant, div_lower


if __name__ == "__main__":
    G, source, div, force = pp_wave()
    actual, expected, invariant, lower = circle()
    print(
        "pp-wave G_uu =", G[0, 0], " divergence =", list(div), " F.div =", list(force)
    )
    print("circle F^2 =", invariant, " lower divergence =", list(lower))
    print("pp-wave Einstein residual =", (G - source).applyfunc(sp.simplify))
    print("circle Ricci residual =", (actual - expected).applyfunc(sp.simplify))
