"""Independent spherical quadrature for a hypothetical four-outcome rule.

Scores are log(q_i) + x_i . Z, with q_i = (1+c)/4 for two outcomes
and (1-c)/4 for the other two.  The winning pair determines a sign.
The tetrahedron has unit *edges*, so every noise difference has the
standard logistic law.  This checks a model calculation, not a Bell experiment.
"""

import argparse
import math

import numpy as np
from scipy.special import roots_legendre


def _radial_cdf(r):
    """CDF of |Z| for isotropic Z in R^3 with standard logistic projections.

    Conditional on radius r, a unit projection is uniform on [-r, r].
    Thus the radial density is -2r f'(r), with f the logistic density.
    Integrating gives P(|Z| < r) = tanh(r/2) - 2r f(r).
    """
    z = np.exp(-r)
    return np.tanh(r / 2) - 2 * r * z / (1 + z) ** 2


def angular_correlation(c, order=128):
    """Return the signed win probability difference using two angular integrals.

    The two positive vertices are (1/sqrt(8), +/-1/2, 0).
    The two negative ones are (-1/sqrt(8), 0, +/-1/2).
    Polar angle theta is measured from the first axis.  Taking the maximum
    within each pair folds the azimuth phi into [0, pi/2] by reflection.
    """
    if not -1 <= c <= 1:
        raise ValueError("c must lie in [-1, 1]")
    if not isinstance(order, (int, np.integer)) or isinstance(order, bool) or order < 1:
        raise ValueError("order must be a positive integer")
    if c in (-1, 0, 1):
        return float(c)

    # Swapping the outcome pairs negates c and the result. Work with |c|.
    gap = 2 * math.atanh(abs(c))
    nodes, weights = roots_legendre(order)
    u = (nodes + 1) / 2
    weights = weights / 2
    phi = (math.pi / 2) * u[:, None]

    # The negative pair's noise advantage per unit radius is
    # w = b sin(theta) - a cos(theta) = slope sin(theta - theta0).
    a = 1 / math.sqrt(2)
    b = (np.sin(phi) - np.cos(phi)) / 2
    slope = np.hypot(a, b)
    theta0 = np.arctan2(a, b)
    span = math.pi - theta0

    # Resolve the thin region near w = 0 even when the log odds are tiny.
    # This rational change maps [0, 1] to [theta0, pi] for each azimuth.
    scale = gap / (gap + span * slope)
    denom = (1 - u) + scale * u
    offset = span * scale * u / denom
    jacobian = span * scale / denom**2
    advantage = slope * np.sin(offset)

    # At c=0 each pair wins half the sphere. For c>0 only directions with
    # w>0 can flip. The signed change is twice their flip probability.
    # Folding four quadrants and scaling phi cancels the sphere factor 4*pi.
    flip = _radial_cdf(gap / advantage)
    integrand = flip * np.sin(theta0 + offset) * jacobian
    result = np.sum(weights[:, None] * weights * integrand)
    return math.copysign(min(1.0, result), c)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=128, help="nodes per angle")
    args = parser.parse_args()
    c0 = 1 / math.sqrt(2)
    f0 = angular_correlation(c0, args.order)
    print(f"Gauss-Legendre order per angle = {args.order}")
    print(f"F(1/sqrt(2)) = {f0:.14f}")
    print(f"Model CHSH = {4 * f0:.14f}")
