"""Reproduce the two exposure plots using the Gaussian integrals and packet grids."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from exposure import RADIUS, measure
from gap_check import endpoint, spectral


def draw():
    navy, teal, orange = "#152D41", "#006D66", "#AD491E"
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
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 4.05), layout="constrained")
    for ax in [left, right]:
        ax.grid(axis="y", color="#D8E3E8", lw=0.65)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylim(-0.02, 1.04)
        ax.set_axisbelow(True)
        ax.set_xlabel("Exposure time  T")
    left.set_title(
        "A   One packet shape, six spin inputs",
        loc="left",
        fontsize=11.5,
        weight="bold",
    )
    left.set_ylabel("Signed displacement per unit time")
    left.set_xlim(0, 3.18)
    times = np.r_[np.linspace(0.02, 2.4, 25), RADIUS, 2.65, 2.8, 2.95]
    pairs = np.array([measure(t, n=48)[0].reshape(3, 2).mean(1) for t in times])
    left.axvspan(RADIUS, 3.18, facecolor="#E2F2EE")
    left.axhline(1 / 3, lw=1, color="#8395A4", ls="--")
    for column, color, name in zip(
        pairs.T, ["#4977AE", orange, "#8C6296"], ["x", "y", "z"]
    ):
        left.plot(times, column, lw=1.6, color=color)
        left.text(3.02, column[-1], name, color=color, va="center", weight="bold")
    left.plot(times, pairs.mean(axis=1), lw=2.4, color=navy)
    left.text(1.54, 0.37, "Mean = 1/3", fontsize=9, weight="bold")
    left.text(2.84, 0.87, "After\nT = R", fontsize=8.5, ha="center", color=teal)
    right.set_title(
        "B   How a gap changes the mean", loc="left", fontsize=11.5, weight="bold"
    )
    right.set_xlim(0, 6)
    t = np.linspace(0, 6, 321)
    for mass, color, label in [(0, teal, "Massless"), (1, orange, "Gap parameter 1")]:
        y = spectral(t, mass)
        right.plot(t, y, lw=2.3, color=color, label=label)
        right.axhline(spectral(np.inf, mass), lw=0.9, ls="--", color=color)
        right.scatter(
            [1.25],
            [endpoint(1.25, mass)[0]],
            s=34,
            color=color,
            edgecolor="white",
            zorder=5,
        )
    right.text(5.8, 0.375, "1/3", color=teal, weight="bold", ha="right")
    right.text(5.8, 0.075, "0.172", color=orange, weight="bold", ha="right")
    right.legend(loc="upper right", frameon=False)
    fig.savefig(
        Path(__file__).resolve().parents[1] / "reconstruction" / "exposure.png", dpi=215
    )
    plt.close(fig)


if __name__ == "__main__":
    draw()
