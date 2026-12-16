"""Reproduce the analytic examples, the tight directional bound and Figure 1.

NumPy calculations check identities on fixed-seed samples. They are neither
a formal proof of the continuous statements nor experimental data.
"""

import argparse
import json
from pathlib import Path

import numpy as np

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
I2 = np.eye(2)
AXIS = np.ones(3) / np.sqrt(3)


def pauli(r):
    return np.einsum("...i,ijk->...jk", r, SIGMA)


def certificate(delta):
    """Return the sharp lower speed ratio q and squared-error bound."""
    d = np.asarray(delta)
    if not np.all((d >= 0) & (d <= 1)):
        raise ValueError("Use a fractional shortfall between zero and one")
    loss = np.minimum(1, 3 * d * (2 - d))
    return np.sqrt(1 - loss), loss


def worst_case(delta):
    q, _ = certificate(delta)
    return np.eye(3) - (1 - q) * np.outer(AXIS, AXIS)


def record(n, w):
    """Pure Bloch directions, positive weights. Return five normalized intervals."""
    w = np.asarray(w) / np.sum(w)
    n = np.asarray(n)
    projectors = (I2 + pauli(n)) / 2
    rho = np.einsum("i,ijk->jk", w, projectors)
    x = w @ n
    # Evaluate optimal bias from spectral decomposition of each difference.
    diff = projectors[:, None] - projectors[None, :]
    D = np.linalg.eigvalsh(diff)[..., -1]
    prices = np.linalg.norm(n[:, None] - n[None, :], axis=-1) / 2
    lo, hi = np.linalg.eigvalsh(rho)
    # exp(-2 eta) = lambda_minus / lambda_plus, well defined at a pure state.
    exp_gap = max(0.0, lo) / hi
    return np.array(
        [
            1 - x @ x,
            4 * np.linalg.det(rho).real,
            2 * w @ (D**2) @ w,
            2 * w @ (prices**2) @ w,
            4 * exp_gap / (1 + exp_gap) ** 2,
        ]
    )


def normalized(rows):
    return rows / np.linalg.norm(rows, axis=-1, keepdims=True)


def checks(seed=1208, count=256):
    rng = np.random.default_rng(seed)
    record_error = boost_error = dirac_error = 0.0
    for _ in range(count):
        n = normalized(rng.normal(size=(6, 3)))
        w = rng.dirichlet(np.ones(len(n)))
        record_error = max(record_error, np.ptp(record(n, w)))
        X = I2 + pauli(w @ n)
        z = rng.uniform(-1, 1)
        S = np.cosh(z / 2) * I2 + np.sinh(z / 2) * pauli(n[0])
        boost_error = max(
            boost_error, abs(np.linalg.det(S @ X @ S.conj().T) - np.linalg.det(X))
        )
        u, w2 = normalized(rng.normal(size=4) + 1j * rng.normal(size=4)).reshape(2, 2)
        velocity = u.conj() @ SIGMA @ u - w2.conj() @ SIGMA @ w2
        budget = np.linalg.norm(velocity) ** 2 + 4 * abs(np.vdot(u, w2)) ** 2
        dirac_error = max(dirac_error, abs(budget - 1))

    examples = []
    for delta in (0, 0.001, 0.01, 0.05, 1 - np.sqrt(2 / 3), 0.2):
        q, loss = certificate(delta)
        M = worst_case(delta)
        speeds = np.linalg.norm(M, axis=1)
        examples.append(
            dict(
                delta=float(delta),
                q=float(q),
                min_signed_axis_max=float(speeds.min()),
                hidden_axis_speed=float(np.linalg.norm(M @ AXIS)),
                max_squared_error=float(loss),
            )
        )
    return dict(
        seed=seed,
        ensembles=count,
        max_record_spread=float(record_error),
        max_boost_det_change=float(boost_error),
        max_pure_dirac_budget_error=float(dirac_error),
        sharp_examples=examples,
    )


def figure(path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    navy, teal, orange = "#152D41", "#006D66", "#AE4D18"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": navy,
            "axes.labelcolor": navy,
            "xtick.color": navy,
            "ytick.color": navy,
            "axes.edgecolor": "#98ABB6",
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.85), layout="constrained")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#D8E3E8", lw=0.7)
        ax.set_axisbelow(True)
        ax.set_ylim(-0.02, 1.06)
    p = np.linspace(0.5, 1, 600)
    left.set_title(
        "A   Two equally likely pure codes", loc="left", weight="bold", fontsize=12
    )
    left.set(
        xlabel="Optimal probability of guessing the code",
        ylabel="Fraction of the limiting speed",
        xlim=(0.5, 1.005),
        xticks=[0.5, 0.6, 0.7, 0.8, 0.9, 1],
    )
    left.plot(p, np.sqrt(1 - (2 * p - 1) ** 2), lw=2.6, color=teal)
    left.scatter([0.75], [np.sqrt(0.75)], color=orange, zorder=5)
    left.annotate(
        "75% correct\n86.6% speed",
        (0.75, np.sqrt(0.75)),
        (0.61, 0.49),
        color=orange,
        arrowprops=dict(arrowstyle="->", color=orange),
    )
    d = np.linspace(0, 0.2, 500)
    q, loss = certificate(d)
    right.set_title(
        "B   Worst hidden direction", loc="left", weight="bold", fontsize=12
    )
    right.set(
        xlabel="Allowed shortfall on the six axes (%)",
        ylabel="Fraction of the limiting speed",
        xlim=(0, 20),
        xticks=[0, 5, 10, 15, 20],
    )
    right.fill_between(100 * d, q, 1 - d, color="#E3EFEE")
    right.plot(100 * d, 1 - d, lw=1.6, ls="--", color=navy)
    right.plot(100 * d, q, lw=2.6, color=teal)
    right.text(10, 0.96, "Axis requirement", ha="left", va="center", fontsize=9)
    right.text(3, 0.48, "Guaranteed minimum\nfor a pure state", color=teal)
    right.scatter([100 * (1 - np.sqrt(2 / 3))], [0], color=orange, zorder=5)
    right.text(17.8, 0.07, "18.35%", ha="right", color=orange)
    fig.savefig(path, dpi=220, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    report = json.dumps(checks(), indent=2, allow_nan=False)
    print(report)
    if args.save:
        args.save.write_text(report + "\n", encoding="utf-8")
    if args.figure:
        figure(args.figure)
