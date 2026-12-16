"""Two triangular loops, four return measurements and a five-site mass matrix.

Run from the repository root. The dense matrix uses a sum of link differences.
The spectral prediction takes only four probabilities, without reading the links.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

if __package__:
    from .transport_cycle import bell_loss, commutator_score, hermitian_basis
else:
    from transport_cycle import bell_loss, commutator_score, hermitian_basis

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
EXCEPTIONAL = np.array([0, (5 - np.sqrt(5)) / 8, 0.5, 0.75, (5 + np.sqrt(5)) / 8, 1])
EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]


def turn(loss, axis):
    """SU(2) lift with nonnegative half trace and the specified axis."""
    axis = np.asarray(axis, dtype=float)
    if not 0 <= loss <= 1 or axis.shape != (3,) or not np.linalg.norm(axis) > 0:
        raise ValueError("Use a probability and nonzero axis in R^3.")
    generator = np.einsum("a,aij->ij", axis / np.linalg.norm(axis), PAULI)
    return np.sqrt(1 - loss) * np.eye(2) + 1j * np.sqrt(loss) * generator


def examples():
    t = np.sqrt(2 / 27)
    return {
        "finite": (turn(3 / 4, [1, 1, 1]), turn(3 / 4, [1, -1, -1])),
        "dense": (turn(3 / 5, [0, 0, 1]), turn(9 / 10, [np.sqrt(1 - t * t), 0, t])),
    }


def measurements(a, b):
    return np.array([bell_loss(u) for u in (a, b, b @ a, b @ a @ a)])


def links(a, b):
    unit = np.eye(2)
    return (unit, unit, a, unit, unit, b)


def laplacian(transports, weights=(1.0,) * 6):
    """Direct construction, also for unequal edge weights and changed frames."""
    if len(transports) != 6 or len(weights) != 6:
        raise ValueError("Exactly six links and six weights required.")
    basis = hermitian_basis(2)
    gradient = np.zeros((6, 4, 5, 4))
    for row, ((source, target), u, w) in enumerate(zip(EDGES, transports, weights)):
        if (
            not np.isfinite(w)
            or w <= 0
            or u.shape != (2, 2)
            or not np.allclose(u.conj().T @ u, np.eye(2), atol=1e-11, rtol=0)
        ):
            raise ValueError("Use positive finite weights and unitary 2 by 2 matrices.")
        image = u @ basis @ u.conj().T
        rotation = np.einsum("aij,bji->ab", basis, image).real
        gradient[row, :, source, :] = -np.sqrt(w) * rotation
        gradient[row, :, target, :] = np.sqrt(w) * np.eye(4)
    gradient = gradient.reshape(24, 20)
    return gradient.T @ gradient


def h(z):
    return z * (3 - z) * (5 - z)


def levels(k):
    """Five squared masses per channel, including multiplicities at k=0 and 8."""
    if k < -1e-10 or k > 8 + 1e-10:
        raise ValueError("The channel invariant is outside [0,8].")
    k = np.clip(k, 0, 8)
    roots = [
        brentq(lambda z: h(z) - k, lo, hi, xtol=1e-14)
        for lo, hi in ((0, 1), (4 / 3, 3), (5, 6))
    ]
    return np.sort([1.0, 3.0, *roots])


def from_losses(losses):
    """Exact compatible inputs only. Finite-sample estimates require error intervals."""
    x, y, z, r = losses
    if not np.all((np.array(losses) >= 0) & (np.array(losses) <= 1)):
        raise ValueError("Expected four probabilities.")
    s = x + y
    d = commutator_score(x, y, z, r)
    if not -1e-12 <= d <= 4 * x * y + 1e-12:
        raise ValueError("Infeasible commutator score.")
    disc = s * s - d
    # Remove cancellation at an exact double root in floating-point examples.
    if abs(disc) < 32 * np.finfo(float).eps:
        disc = 0.0
    spread = np.sqrt(max(disc, 0))
    return np.sort(
        np.concatenate(
            [levels(k) for k in (0, 4 * s, 2 * (s - spread), 2 * (s + spread))]
        )
    )


def inverse(squares):
    """Recover scale, sum of losses and commutator from complete noiseless masses."""
    squares = np.asarray(squares, dtype=float)
    if squares.shape != (20,) or not np.all(np.isfinite(squares)) or squares.sum() <= 0:
        raise ValueError("Use all twenty squared masses with positive sum.")
    scale = squares.sum() / 48
    lam = squares / scale
    s = (sum(lam**3) - 720) / 24
    d = (68336 + 13056 * s + 96 * s * s - sum(lam**6)) / 24
    return scale, s, d


def certificate(losses, error):
    """Sufficient for dense rotations given simultaneous absolute error per loss."""
    x, y, *_ = losses
    if error < 0 or not np.all((np.array(losses) >= 0) & (np.array(losses) <= 1)):
        raise ValueError("Invalid probabilities or uncertainty.")
    d = commutator_score(*losses)
    clear = max(min(abs(x - EXCEPTIONAL)), min(abs(y - EXCEPTIONAL)))
    return bool(d > 12 * error and max(x, y) + error < 1 and clear > error)


def error_radius(trials, alpha=0.05):
    if trials <= 0 or not 0 < alpha < 1:
        raise ValueError("Use positive trials and 0 < alpha < 1.")
    return np.sqrt(np.log(8 / alpha) / (2 * trials))


def report():
    records = {}
    for key, (a, b) in examples().items():
        p = measurements(a, b)
        matrix = laplacian(links(a, b))
        spectrum = np.linalg.eigvalsh(matrix)
        stronger = laplacian(links(a, b), (2.0, 2.0, 2.0, 1.0, 1.0, 1.0))
        records[key] = {
            "losses_A_B_BA_BAA": p.tolist(),
            "S": float(p[0] + p[1]),
            "D": float(commutator_score(*p)),
            "squared_masses": spectrum.tolist(),
            "predicted_from_returns": from_losses(p).tolist(),
            "trace_cube_after_doubling_left_weights": np.trace(
                np.linalg.matrix_power(stronger, 3)
            ),
            "density_certificate_at_error_0.03": certificate(p, 0.03),
        }
    records["hoeffding_radius_4000_per_setting_alpha_0.05"] = error_radius(4000)

    def clean(item):
        if isinstance(item, dict):
            return {k: clean(v) for k, v in item.items()}
        if isinstance(item, list):
            return [clean(v) for v in item]
        if isinstance(item, bool):
            return item
        return round(float(item), 9) + 0.0

    return clean(records)


def figure(path):
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(
        1,
        2,
        figsize=(9.3, 3.5),
        gridspec_kw={"width_ratios": [1.25, 1]},
        layout="constrained",
    )
    palette = ["#265BA3", "#AB470C"]
    ink = "#152D41"
    for index, (key, (a, b)) in enumerate(examples().items()):
        color = palette[index]
        vals = np.linalg.eigvalsh(laplacian(links(a, b)))
        style = (
            dict(color=color, s=36, marker="o")
            if index == 0
            else dict(
                edgecolors=color, facecolors="none", s=87, marker="o", linewidth=1.45
            )
        )
        left.scatter(np.arange(1, 21), vals, label=key.capitalize(), **style)
        bars = right.bar(
            np.arange(4) + (index - 0.5) * 0.36,
            100 * measurements(a, b),
            width=0.34,
            color=color,
        )
        right.bar_label(bars, fmt="%.0f", fontsize=9, color=ink, padding=2)
    left.set_title("A   Identical squared masses", loc="left", weight="bold", color=ink)
    left.set_xlabel("Mode in order of mass")
    left.set_ylabel(r"$m^2/\mu^2$")
    left.set_xticks([1, 5, 10, 15, 20])
    left.legend(frameon=False, loc="upper left", fontsize=9)
    right.set_title("B   Different return losses", loc="left", weight="bold", color=ink)
    right.set_ylabel("Failure probability (%)")
    right.set_xticks(np.arange(4), ["A", "B", "BA", r"$BA^2$"])
    right.set_ylim(0, 116)
    right.set_xlabel("Measured circuit")
    for ax in (left, right):
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#9FADB2")
        ax.tick_params(colors=ink, labelsize=9)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E4EBEC")
    fig.savefig(path, dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    data = json.dumps(report(), indent=2) + "\n"
    if args.save:
        args.save.write_text(data, encoding="utf-8", newline="\n")
    else:
        print(data, end="")
    if args.figure:
        figure(args.figure)
