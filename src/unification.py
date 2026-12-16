"""Study 5. Exterior records, the one-loop matching test and entropy action.

No parameter search is used to bound all positive record biases. The optional
two-bias example fits the gauge sector alone to show the bound is nonvacuous.
"""

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.special import zeta


# Order throughout: SU(5)-normalized hypercharge, weak, color.
DATA = np.array([127.930, 0.23122, 0.1180, 91.1879])
WIDTH = np.array([0.008, 0.00006, 0.0009, 0.0020])
BETA = np.array([41 / 10, -19 / 6, -7])
N = np.array([115, -333, 218])
V = np.array([5, -3, -2])
H = np.array([55, -141, 96])
M_BAR = 2.435e18
ENTROPY_RATIO = 9 * zeta(3) / (2 * math.log(2))


def recall_bound(k, r):
    return min(1.0, k / math.comb(k, r))


def admissible(blocks, threshold=1.0):
    """Check all proper pools and the single-singlet constraint."""
    if len(blocks) < 2 or min(blocks) < 2 or sum(blocks) % 2 == 0:
        return False
    for i in range(1, len(blocks)):
        for pool in itertools.combinations(blocks, i):
            k = sum(pool)
            if recall_bound(k, k // 2) < threshold:
                return False
    return True


def tower(n):
    return np.array([v for v in itertools.product([0, 1], repeat=n) if sum(v) % 2 == 0])


def sector_indices(c, w):
    if not (c > 0 and w > 0):
        raise ValueError("Both slot weights must be positive.")
    return np.array(
        [
            (8 * c * c + 6 * w * w + c * w + 3 * c**3 * w + 2 * c * c * w * w) / 10,
            (3 * c * w + c**3 * w) / 2,
            (c * c + 2 * c * w + c * c * w * w) / 2,
        ]
    )


def rank(c, w):
    return 1 + 3 * c * c + w * w + 6 * c * w + 2 * c**3 * w + 3 * c * c * w * w


def from_subsets(c, w):
    """Piecewise diagonal Cartan generators on the sixteen occupation states."""
    states = tower(5)
    weights = c ** states[:, :3].sum(axis=1) * w ** states[:, 3:].sum(axis=1)
    generators = np.array([[-2, -2, -2, 3, 3], [0, 0, 0, 1, -1], [1, -1, 0, 0, 0]]) / 2
    generators[0] /= math.sqrt(15)
    return weights.sum(), weights @ (states @ generators.T) ** 2


def inputs(data=DATA):
    a, sw2, strong, _ = data
    return np.array([3 * a * (1 - sw2) / 5, a * sw2, 1 / strong])


def scale(t, mz=DATA[3]):
    return mz * np.exp(2 * np.pi * t)


def pair_crossings(data=DATA):
    a = inputs(data)
    out = {}
    for i, j in itertools.combinations(range(3), 2):
        t = (a[i] - a[j]) / (BETA[i] - BETA[j])
        out[f"{i + 1}{j + 1}"] = {
            "t": t,
            "GeV": scale(t, data[3]),
            "inverse": (a - BETA * t).tolist(),
        }
    return out


def best_uniform(data=DATA):
    """Exact L-infinity fit using a vector perpendicular to both free directions."""
    a = inputs(data)
    t = (a[0] - a[2]) / (BETA[0] - BETA[2])
    y = a - BETA * t
    return {
        "t": t,
        "GeV": scale(t, data[3]),
        "common_inverse": (max(y) + min(y)) / 2,
        "minimum_max_shift": abs(N @ a) / sum(abs(N)),
    }


def bounds(widths=0.0, shift=0.0):
    """Conservative box calculation retaining the shared EM input in the H test."""
    if widths < 0 or shift < 0:
        raise ValueError("Nonnegative radii required.")
    rows = [
        DATA + widths * WIDTH * np.array(sign)
        for sign in itertools.product([-1, 1], repeat=4)
    ]
    corners = np.array([inputs(row) for row in rows])
    hi, lo = corners.max(axis=0) + shift, corners.min(axis=0) - shift
    test_h = np.max(corners @ H) + shift * sum(abs(H))
    t_max = (V @ np.where(V > 0, hi, lo)) / (V @ BETA)
    gap = lo[1] - hi[2] - (BETA[1] - BETA[2]) * t_max
    if test_h >= 0 or gap <= 0:
        raise ValueError("These wider inputs leave the certificate inconclusive.")
    cap = scale(t_max, DATA[3] + widths * WIDTH[3])
    cr_max = np.array([0, 4, 6]) @ (hi - BETA * t_max)
    k = cr_max * cap**2 / (16 * np.pi)
    return {
        "widths": widths,
        "max_net_shift": shift,
        "h_max": test_h,
        "t_upper": t_max,
        "scale_upper_GeV": cap,
        "a2_minus_a3_lower": gap,
        "C_rank_upper": cr_max,
        "heat_gravity_upper_GeV": np.sqrt(k),
        "entropy_gravity_upper_GeV": np.sqrt(k * ENTROPY_RATIO),
        "observed_to_upper_bound": M_BAR / np.sqrt(k * ENTROPY_RATIO),
        "required_moment_ratio_lower": M_BAR**2 / k,
        "required_rms_GeV_lower": M_BAR
        * np.sqrt(16 * np.pi / (cr_max * ENTROPY_RATIO)),
        "extra_neutral_to_rank_lower": M_BAR**2 / (k * ENTROPY_RATIO) - 1,
        "uniform_needed_shift_lower": min(abs(N @ a) / sum(abs(N)) for a in corners),
    }


def interval():
    a = inputs()
    return ((V @ a - 6 * a[2]) / 86, (V @ a) / 44)


def analytic_weights(t):
    """Unique positive solution for central gauge inputs, no gravitational datum used."""
    lo, hi = interval()
    if not lo < t < hi:
        raise ValueError("Scale lies outside the open positive solution interval.")
    a = inputs() - BETA * t
    x = (V @ a) / 3
    y = 2 * (a[1] - a[2])
    # Rationalize the quadratic formula to stay stable at the upper endpoint.
    z = 4 * a[1] / (np.sqrt((y - 3 * x) ** 2 + 32 * x * a[1]) + y - 3 * x)
    p = 1 + y / (x * z)
    return np.sqrt(p * z / (z - 1)), np.sqrt(p * (z - 1) / z), x * z * (z - 1) / p


def gauge_only(t=3.0):
    """Solve at one fixed matching scale. No gravity datum is used in the fit."""
    goal = inputs() - BETA * t

    def residual(v):
        c, w, coef = np.exp(v)
        return coef * sector_indices(c, w) - goal

    fit = least_squares(residual, [1.0, -0.45, 1.4], gtol=1e-13, ftol=1e-13, xtol=1e-13)
    if max(abs(fit.fun)) > 1e-9:
        raise ValueError("Gauge-only example did not converge.")
    c, w, coef = np.exp(fit.x)
    cr = coef * rank(c, w)
    return {
        "t": t,
        "GeV": scale(t),
        "c": c,
        "w": w,
        "C": coef,
        "target": goal.tolist(),
        "matched": (coef * sector_indices(c, w)).tolist(),
        "C_rank": cr,
        "Mbar_GeV": scale(t) * np.sqrt(cr * ENTROPY_RATIO / (16 * np.pi)),
    }


def report():
    states = tower(5)
    six_y = states @ np.array([-2, -2, -2, 3, 3])
    raw = {
        "inputs": {
            "inverse_em": DATA[0],
            "sin2": DATA[1],
            "alpha3": DATA[2],
            "MZ_GeV": DATA[3],
        },
        "inverse_MZ": inputs().tolist(),
        "SM_slopes": BETA.tolist(),
        "selected_blocks_up_to_8": [
            list(b)
            for n in (2, 3, 4)
            for b in itertools.combinations_with_replacement(range(2, 9), n)
            if admissible(b)
        ],
        "six_Y_counts": {str(j): int(sum(six_y == j)) for j in sorted(set(six_y))},
        "sum_six_Y": int(sum(six_y)),
        "sum_six_Y_cubed": int(sum(six_y**3)),
        "pair_crossings": pair_crossings(),
        "best_uniform": best_uniform(),
        "entropy_moment_ratio": ENTROPY_RATIO,
        "reduced_Planck_GeV": M_BAR,
        "central": bounds(),
        "stress_test": bounds(3, 0.30),
        "gauge_only": gauge_only(),
        "allowed_t_open": list(interval()),
        "allowed_GeV_open": [scale(t) for t in interval()],
        "analytic_weights_t_3": list(analytic_weights(3.0)),
    }

    def clean(item):
        if isinstance(item, dict):
            return {k: clean(v) for k, v in item.items()}
        if isinstance(item, list):
            return [clean(v) for v in item]
        if isinstance(item, (float, np.floating)):
            return float(f"{item:.11g}")
        return item

    return clean(raw)


def plot(path):
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(
        1,
        2,
        figsize=(9.5, 3.35),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.3, 1]},
    )
    navy, blue, rust, green = "#152D41", "#265BA3", "#AB470C", "#006D66"
    xx = np.linspace(2, 19, 301)
    t = (xx * np.log(10) - np.log(DATA[3])) / (2 * np.pi)
    for a, b, c, s in zip(
        inputs(), BETA, (blue, rust, green), ("Hypercharge", "Weak", "Strong")
    ):
        left.plot(xx, a - b * t, color=c, lw=2.2, label=s)
    for i, key in enumerate(("12", "13", "23")):
        p = pair_crossings()[key]
        left.scatter(
            np.log10(p["GeV"]),
            p["inverse"][int(key[0]) - 1],
            facecolor="white",
            edgecolor=navy,
            zorder=5,
            s=34,
        )
    left.set_xlabel(r"Energy scale   $\log_{10}(\mu/\mathrm{GeV})$")
    left.set_ylabel(r"Inverse coupling   $\alpha_i^{-1}$")
    left.set_xlim(2, 19)
    left.set_xticks([2, 6, 10, 14, 18])
    left.set_title(
        "A   Three separate crossings", color=navy, loc="left", weight="bold"
    )
    left.legend(fontsize=8, loc="lower right", frameon=False)
    right.set_title("B   Gravity scale", color=navy, loc="left", weight="bold")
    right.set_xlim(13, 19.4)
    right.set_ylim(-0.5, 2.7)
    for i, (label, value, color) in enumerate(
        [
            ("Entropy model upper bound", bounds()["entropy_gravity_upper_GeV"], blue),
            (
                "Stress test upper bound",
                bounds(3, 0.30)["entropy_gravity_upper_GeV"],
                rust,
            ),
            ("Measured gravity benchmark", M_BAR, green),
        ]
    ):
        y = 2 - i
        p = np.log10(value)
        right.hlines(y, 13, p, color=color, lw=2.3)
        right.scatter(p, y, s=50, marker="<" if i < 2 else "o", color=color)
        right.text(13.06, y + 0.20, label, color=navy, fontsize=9)
        mant, exp = f"{value:.3e}".split("e")
        right.text(
            p,
            y - 0.13,
            "$" + mant + r"\times 10^{" + str(int(exp)) + "}$",
            ha="center",
            va="top",
            fontsize=9,
            color=color,
        )
    right.set_yticks([])
    right.set_xticks(range(13, 20))
    right.set_xlabel(r"Reduced Planck scale   $\log_{10}(M/\mathrm{GeV})$")
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(color="#E3EBEE", axis="x")
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#92A9AD")
        ax.tick_params(labelsize=9, colors=navy)
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    output = json.dumps(report(), indent=2) + "\n"
    if args.save:
        args.save.write_text(output, encoding="utf8", newline="\n")
    else:
        print(output, end="")
    if args.figure:
        plot(args.figure)
