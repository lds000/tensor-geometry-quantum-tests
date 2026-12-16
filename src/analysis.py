"""One-dimensional calculation, detector tests, and Bell-count reconstruction.

Run from any directory with Python 3.10+ and SciPy.  No remote calls.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "data" / "meraner_counts.csv"
C = 1 / math.sqrt(2)


def average(fn):
    """Set s=tan(u), so the integration measure is uniform."""

    def integrand(u):
        a = 2 / math.sqrt(3 - math.tan(u) ** 2)
        return fn(a)

    result, err = quad(integrand, 0, math.pi / 4, epsabs=1e-13, epsrel=1e-13)
    if err > 1e-10:
        raise ArithmeticError("Integral failed to converge")
    return 4 * result / math.pi


def response(c):
    """F(c) for the tetrahedral log-score hypothesis, without fitted parameters."""
    if not -1 <= c <= 1:
        raise ValueError("Expected correlation between -1 and 1")
    if abs(c) == 1:
        return float(c)
    return average(lambda a: math.tanh(a * math.atanh(c)))


def slope(c):
    if not -1 < c < 1:
        raise ValueError("Evaluate slope in the open interval")
    return average(lambda a: a * (1 - math.tanh(a * math.atanh(c)) ** 2) / (1 - c * c))


def split_change(c):
    """Alice's change in P(+) on a product state when Bob splits his label."""
    return (response(c) - c) / 2


def scan(n=6, strength=1.0, visibility=1.0, offset=0.0):
    """Opposite minus equal polarization outcomes at n equally spaced angles in [0,180) degrees.

    This interpolation is defined only for the proposed restricted angle test.
    Visibility multiplies the output. Offset is an optional constant background
    in a linear observable. Arbitrary offsets need not be physical correlations.
    """
    if not isinstance(n, int) or n < 4 or n % 2:
        raise ValueError("Use an even number of at least four settings")
    if not (0 <= strength <= 1 and 0 <= visibility <= 1):
        raise ValueError("Strength and visibility must be in [0,1]")
    observations = []
    for j in range(n):
        c = math.cos(2 * math.pi * j / n)
        observations.append(
            offset + visibility * ((1 - strength) * c + strength * response(c))
        )
    return observations


def witness(observations):
    if len(observations) < 4 or len(observations) % 2:
        raise ValueError("An even number of at least four angles is required")
    return sum((-1) ** j * v for j, v in enumerate(observations)) / len(observations)


def reconstruct(path=CSV):
    """Poisson counting uncertainty from independent projection totals only."""
    rows = {}
    with open(path, encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["setting"]
            if key in rows:
                raise ValueError("Duplicate setting")
            a, b, c, d = [int(row[name]) for name in ("pp", "pm", "mp", "mm")]
            total = a + b + c + d
            if min(a, b, c, d) < 0 or total == 0:
                raise ValueError("Invalid counts")
            rows[key] = {"N": total, "E": (a - b - c + d) / total}
    if set(rows) != {"00", "01", "10", "11"}:
        raise ValueError("Missing or unknown setting")
    s = abs(sum((-1 if key == "01" else 1) * r["E"] for key, r in rows.items()))
    sigma = math.sqrt(sum((1 - r["E"] ** 2) / r["N"] for r in rows.values()))
    return {
        "rows": rows,
        "events": sum(r["N"] for r in rows.values()),
        "S": s,
        "sigma_counting": sigma,
    }


def results():
    counts = reconstruct()
    peak = brentq(lambda x: slope(x) - 1, 0, 0.99)
    f = response(C)
    return {
        "quantum": {"S_at_nominal_angles": 2 * math.sqrt(2), "W6": 0.0, "W10": 0.0},
        "tetrahedral_hypothesis": {
            "F_1_sqrt2": f,
            "S_at_nominal_angles": 4 * f,
            "W6": witness(scan(6)),
            "W10": witness(scan(10)),
            "W10_over_W6": witness(scan(10)) / witness(scan(6)),
            "F_half": response(0.5),
            "slope_at_zero": slope(0),
            "product_shift_at_CHSH": split_change(C),
            "product_shift_max": split_change(peak),
            "peak_c": peak,
            "product_shift_at_p_three_quarters": split_change(0.5),
        },
        "meraner_table_A2": counts,
        "post_response_scales_if_only_S_is_matched": {
            "ordinary": counts["S"] / (4 * C),
            "tetrahedral": counts["S"] / (4 * f),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, help="also save a JSON copy")
    args = parser.parse_args()
    report = json.dumps(results(), indent=2, allow_nan=False)
    print(report)
    if args.save:
        args.save.write_text(report + "\n", encoding="utf-8")
