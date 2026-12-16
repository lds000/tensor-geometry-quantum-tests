"""Compare a measured return probability with a Hermitian-vector mass matrix."""

import argparse
import json
from pathlib import Path

import numpy as np


def hermitian_basis(d):
    """Real orthonormal basis in the trace inner product, including the center."""
    basis = []
    for a in range(d):
        element = np.zeros((d, d), dtype=complex)
        element[a, a] = 1
        basis.append(element)
        for b in range(a):
            for value in (1, 1j):
                element = np.zeros((d, d), dtype=complex)
                element[a, b] = value / np.sqrt(2)
                element[b, a] = element[a, b].conjugate()
                basis.append(element)
    return np.array(basis)


def holonomy(links):
    """The first link acts first, on column vectors."""
    product = np.eye(links[0].shape[0])
    for link in links:
        product = link @ product
    return product


def bell_loss(loop):
    """Contract (W tensor I) with the normalized identity state at the base site."""
    d = len(loop)
    state = np.eye(d).ravel() / np.sqrt(d)
    final = np.kron(loop, np.eye(d)) @ state
    return float(np.clip(1 - abs(np.vdot(state, final)) ** 2, 0, 1))


def mass_matrix(links, weights):
    """Build D.T @ D directly from the separate weighted link differences."""
    n = len(links)
    d = len(links[0])
    w = np.asarray(weights, dtype=float)
    if n < 3 or w.shape != (n,) or not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError("Provide at least three links with positive finite weights.")
    basis = hermitian_basis(d)
    block = d * d
    diff = np.zeros((n * block, n * block))
    for j, link in enumerate(links):
        if link.shape != (d, d) or not np.allclose(
            link.conj().T @ link, np.eye(d), rtol=0, atol=1e-10
        ):
            raise ValueError("Links must be unitary and of the same size.")
        images = link @ basis @ link.conj().T
        action = np.einsum("iab,jba->ij", basis, images).real
        a = j * block
        b = (j + 1) % n * block
        rows = slice(a, a + block)
        diff[rows, rows] = -np.sqrt(w[j]) * action
        diff[rows, b : b + block] = np.sqrt(w[j]) * np.eye(block)
    return diff.T @ diff


def phase_spectrum(loop, n, weight=1.0):
    """Independent formula for the eigenvalues m^2 with uniform weights."""
    angles = np.angle(np.linalg.eigvals(loop))
    differences = angles[:, None] - angles[None, :]
    shifts = (2 * np.pi * np.arange(n))[:, None, None]
    return np.sort((4 * weight * np.sin((shifts + differences) / (2 * n)) ** 2).ravel())


def clock_loss(delta, label):
    """Extra hypothesis of a common two-level generator sampled at log(label)."""
    return np.sin(0.5 * delta * np.log(label)) ** 2


def bounded_loss(p2, label):
    """Predict a held-out return given abs(delta) <= pi/log(2)."""
    if not 0 <= p2 <= 1 or label <= 0:
        raise ValueError("Need a probability and a positive label.")
    return clock_loss(2 * np.arcsin(np.sqrt(p2)) / np.log(2), label)


def rejection_threshold(trials, alpha):
    """Hoeffding simultaneous error bound on the four-measurement score."""
    if trials <= 0 or not 0 < alpha < 1:
        raise ValueError("Use positive trials and 0 < alpha < 1.")
    return 12 * np.sqrt(np.log(8 / alpha) / (2 * trials))


def composition_residual(p, q, r):
    """Inputs are Bell losses at two labels and their product."""
    a, b, c = 1 - 2 * np.array([p, q, r])
    return (c - a * b) ** 2 - (1 - a * a) * (1 - b * b)


def commutator_score(p2, p3, p6, p12):
    """For W6=W3 W2 and W12=W6 W2, this equals half the squared commutator norm."""
    a, b, c, d = 1 - 2 * np.array([p2, p3, p6, p12])
    return 2 * a * c - d - b


def triangle(phi, weight=1.0):
    links = [np.eye(2), np.eye(2), np.diag([1, np.exp(1j * phi)])]
    masses2 = np.linalg.eigvalsh(mass_matrix(links, [weight] * 3))
    m2, m4, m6 = [np.mean(masses2**j) for j in (1, 2, 3)]
    return {
        "phi_over_pi": phi / np.pi,
        "mass_squared": masses2.tolist(),
        "mean_m2_m4_m6": [m2, m4, m6],
        "bell_loss": bell_loss(holonomy(links)),
        "loss_from_masses": 4 * m6 / m2**3 - 9,
        "ratio_m4_to_m2_squared": m4 / m2**2,
    }


def report():
    gaps = [np.pi * (1 / np.log(2) + s / np.log(3)) for s in (1, -1)]
    x = 1j * np.array([[0, 1], [1, 0]])
    z = 1j * np.diag([1, -1])
    losses = [bell_loss(u) for u in (x, z, z @ x, z @ x @ x)]

    def clean(value):
        if isinstance(value, dict):
            return {key: clean(item) for key, item in value.items()}
        if isinstance(value, list):
            return [clean(item) for item in value]
        return round(float(value), 11) + 0.0

    return clean(
        {
            "triangles_mu_1": [triangle(x) for x in (0, np.pi / 2, np.pi)],
            "alias_examples": [
                {
                    "gap": gap,
                    "loss_by_label": {
                        str(s): clock_loss(gap, s) for s in (2, 3, 5, 6, 12)
                    },
                }
                for gap in gaps
            ],
            "bounded_example": [
                {"p2": p, "predicted_p5": bounded_loss(p, 5)}
                for p in (0.29, 0.30, 0.31)
            ],
            "threshold_1000_per_setting_alpha_0.05": rejection_threshold(1000, 0.05),
            "different_axes": {
                "losses_at_2_3_6_12": losses,
                "commutator_score": commutator_score(*losses),
                "three_label_residual": composition_residual(*losses[:3]),
            },
        }
    )


def plot(path):
    import matplotlib.pyplot as plt

    phi = np.linspace(0, np.pi, 121)
    points = [triangle(x) for x in phi]
    fig, axes = plt.subplots(1, 2, figsize=(9.1, 3.2), layout="constrained")
    navy, teal, rust = "#152D41", "#006D66", "#BA4E25"
    t = phi / np.pi
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.spines[["bottom", "left"]].set_color("#9FADB2")
        axis.tick_params(colors=navy, labelsize=9)
        axis.grid(axis="y", color="#E4EBEC")
        axis.set_xlim(-0.02, 1.02)
        axis.set_xticks([0, 0.25, 0.5, 0.75, 1])
        axis.set_xlabel(r"Relative loop phase $\phi/\pi$", color=navy)
    axes[0].set_title("A   Squared masses", loc="left", color=navy, weight="bold")
    # The two neutral generators and the two charged generators have
    # degenerate partners, so draw each distinct branch just once.
    for level in (0, 3):
        axes[0].plot(t, t * 0 + level, color=navy, ls="--", lw=1.8)
    for ell in range(3):
        axes[0].plot(t, 4 * np.sin((2 * np.pi * ell + phi) / 6) ** 2, color=teal, lw=2)
    axes[0].set_ylabel(r"$m^2/\mu^2$", color=navy)
    axes[0].set_yticks(range(5))
    axes[1].set_title(
        "B   Two ways to measure the twist", loc="left", color=navy, weight="bold"
    )
    axes[1].plot(
        t, [p["bell_loss"] for p in points], lw=2.3, color=teal, label="Entangled pair"
    )
    axes[1].scatter(
        t[::12],
        [p["loss_from_masses"] for p in points[::12]],
        facecolors="white",
        edgecolors=rust,
        linewidths=1.5,
        zorder=3,
        label="Mass spectrum",
    )
    axes[1].set_ylabel("Return failure probability", color=navy)
    axes[1].legend(frameon=False, fontsize=9, loc="upper left")
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    output = json.dumps(report(), indent=2) + "\n"
    if args.save:
        args.save.write_text(output, encoding="utf-8", newline="\n")
    else:
        print(output, end="")
    if args.figure:
        plot(args.figure)
