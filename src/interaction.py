"""Offline checks for the null response and charge-to-mass study.

The torus is a spectral example with fixed profiles. Its metric is not
asserted to solve any higher-dimensional gravitational field equations.
"""

import argparse
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

TETRA = np.array([s for s in product([-1, 1], repeat=3) if np.prod(s) == 1]) / np.sqrt(
    3
)
AXES = np.eye(3)
NULLS = np.vstack(
    [AXES, -AXES, [(a + b) / np.sqrt(2) for a, b in combinations(AXES, 2)]]
)
ETA = np.diag([1.0, -1.0, -1.0, -1.0])
# 2022 CODATA central values, https://physics.nist.gov/cuu/Constants/Table/allascii.txt
ALPHA = 7.2973525643e-3
PLANCK_GEV = 1.220890e19
ELECTRON_GEV = 0.51099895069e-3


def benchmark():
    mass = np.sqrt(ALPHA) * PLANCK_GEV / 2
    ratio = mass / ELECTRON_GEV
    return {
        "charge_floor_GeV": mass,
        "electron_scale_ratio": ratio,
        "minimum_scalar_bits": 2 * np.log2(ratio),
        "max_90_percent_volume_fraction": 10 / ratio**2,
        "light_overlap_floor": ratio**2 - 1,
    }


def route_comparison(step):
    """Two noncommuting unitary links, constant connection, one screen vector."""
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]], complex)
    U, V = expm(-1j * step * X), expm(-1j * step * Y)
    hol = V.conj().T @ U.conj().T @ V @ U
    p = np.linalg.norm(np.eye(2) - hol, "fro") ** 2 / 8
    return float(-4 * np.log1p(-p) / step**4)


def null_design():
    """Evaluate the nine contractions on a trace representative with D00=0."""
    K = np.column_stack([np.ones(9), NULLS])
    basis = [(i, j) for i in range(4) for j in range(i, 4) if i + j]
    return np.column_stack([(1 if i == j else 2) * K[:, i] * K[:, j] for i, j in basis])


def response_check():
    """Differentiate the two-form probe before reconstructing the test residual."""
    E = np.array([1.0, -2.0, 0.5, 0.75])
    responses = []
    divs = []
    for n in TETRA:
        m = np.cross(n, AXES[0])
        m /= np.linalg.norm(m)
        k, e = np.r_[1.0, n], np.r_[0.0, m]
        dF = np.einsum("a,bc->abc", k, np.outer(k, e) - np.outer(e, k))
        divs.append(np.einsum("ab,abc->c", ETA, dF))
        diff = np.einsum("abc,c->ab", dF, E)
        responses.append(-((diff - diff.T)[0] @ e))
    P = np.column_stack([np.ones(4), TETRA])
    inverse = np.linalg.inv(P)
    signs = np.array(list(product([-1.0, 1.0], repeat=4)))
    return {
        "metric_design_rank": int(np.linalg.matrix_rank(null_design())),
        "metric_max_shear_error_gain": float(
            np.linalg.norm(np.linalg.inv(null_design())[4], ord=1)
        ),
        "tetrahedral_error_gain": np.linalg.norm(signs @ inverse.T, axis=1).max(),
        "reconstruction_error": np.linalg.norm(inverse @ responses - E),
        "probe_divergence_error": np.max(np.abs(divs)),
    }


def torus(B=5.0, n=36, contrast=0.75):
    """Even Fourier Galerkin basis up to cos(nz), q=1 and bare mass zero."""
    if not (B > 0 and n >= 1 and abs(contrast) < 1):
        raise ValueError("Require B>0, at least one harmonic and positive radius")
    z = np.linspace(0, 2 * np.pi, max(512, 12 * n), endpoint=False)
    L = 1 + contrast * np.cos(z)
    mu = L / L.sum()
    f = np.arange(n + 1)
    basis = np.sqrt(2) * np.cos(np.outer(z, f))
    basis[:, 0] = 1
    diff = -np.sqrt(2) * f * np.sin(np.outer(z, f)) / B
    gram = basis.T @ (mu[:, None] * basis)
    stiffness = diff.T @ (mu[:, None] * diff)
    potential = basis.T @ ((mu / L**2)[:, None] * basis)
    masses, vecs = eigh(stiffness + potential, gram)
    lam, neutral = eigh(stiffness, gram)
    u = basis @ vecs[:, 0]
    if mu @ u < 0:
        u = -u
    p = u * u
    M2 = masses[0]
    mean_square = mu @ L**2
    R2 = 1 / (mean_square * M2)
    coeff = (basis @ neutral).T @ (mu * p)
    weights = coeff[1:] ** 2
    x = lam[1:] / M2
    cap = np.maximum(0.0, 1 - 0.75 * x)
    gradient = 2 * u * (diff @ vecs[:, 0])
    total = mu @ (p * p)
    s = np.geomspace(0.001, 100, 151)
    susceptibility = (s[:, None] / (s[:, None] + x)) @ weights
    return {
        "B": float(B),
        "harmonics": int(n),
        "M_squared": M2,
        "mean_radius_squared": mean_square,
        "R_squared": R2,
        "overlap_amplitude": float(mu @ np.abs(u)),
        "lowest_even_neutral_squared": lam[1],
        "zero_mode_weight": coeff[0] ** 2,
        "density_norm_squared": total,
        "omitted_density_weight": total - coeff @ coeff,
        "mode_energy_error": float(
            abs(M2 * total - 0.75 * (mu @ gradient**2) - mu @ (p * p / L**2))
        ),
        "light_weight": float(weights[x < 4 / 3].sum()),
        "weighted_light_sum": float(cap @ weights),
        "predicted_floor": float(max(0, R2 - 1)),
        "normalized_mass_squared": x,
        "weights": weights,
        "s_over_M2": s,
        "susceptibility": susceptibility,
    }


def floor(t, R2):
    x = np.minimum(np.asarray(t), 1.0)
    return max(0.0, R2 - 1) * 4 * x / (1 + x) ** 2


def report():
    examples = [torus(n=n) for n in (12, 24, 48)]
    return {
        "CODATA_2022": benchmark(),
        "null_probes": response_check(),
        "route_cost": [
            {"side": s, "cost": route_comparison(s)} for s in (0.2, 0.1, 0.05, 0.025)
        ],
        "torus": [{k: v for k, v in r.items() if np.ndim(v) == 0} for r in examples],
    }


def figure(path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    navy, teal, rust = "#152D41", "#006D66", "#A54316"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": navy,
            "xtick.color": navy,
            "ytick.color": navy,
            "axes.labelcolor": navy,
            "axes.edgecolor": "#9EADB6",
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.95), layout="constrained")
    for ax in [left, right]:
        ax.grid(axis="y", color="#D8E3E8", lw=0.7)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    r = torus(n=48)
    x, y = r["normalized_mass_squared"], r["weights"]
    left.set_title("A   Where the overlap goes", loc="left", weight="bold", fontsize=12)
    left.set(
        xlim=(0, 3.6),
        ylim=(0, max(y) * 1.19),
        xlabel=r"Neutral squared mass  $\lambda_n/M^2$",
        ylabel=r"Squared overlap  $|c_n|^2$",
    )
    left.axvspan(0, 4 / 3, color="#E0F1EF", zorder=0)
    left.axvline(4 / 3, color=teal, lw=1, ls="--")
    left.text(1.43, max(y) * 1.02, "Threshold  4/3", color=teal)
    left.vlines(x, 0, y, lw=3, color=navy)
    left.scatter(x, y, s=23, color=navy)
    right.set_title(
        "B   Neutral response and its lower bound",
        loc="left",
        weight="bold",
        fontsize=11.5,
    )
    s = r["s_over_M2"]
    right.semilogx(
        s, r["susceptibility"], color=teal, lw=2.5, label="Computed spectrum"
    )
    right.semilogx(
        s, floor(s, r["R_squared"]), color=rust, lw=2, ls="--", label="Required minimum"
    )
    right.set(
        xlim=(s.min(), s.max()),
        ylim=(0, max(r["susceptibility"]) * 1.1),
        xlabel=r"Squared momentum  $s/M^2$",
        ylabel="Response relative to zero mode",
    )
    right.legend(loc="upper left", frameon=False, fontsize=9)
    fig.savefig(path, dpi=215)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    out = json.dumps(report(), indent=2, allow_nan=False)
    print(out)
    if args.save:
        args.save.write_text(out + "\n", encoding="utf-8")
    if args.figure:
        figure(args.figure)
