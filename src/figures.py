"""Build the two-panel figure from the response function, without remote assets."""

import os

os.environ.setdefault("SOURCE_DATE_EPOCH", "1797379200")
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from analysis import ROOT, C, response, results

teal, orange, ink = "#00756b", "#b34220", "#162b41"
plt.rcParams.update(
    {
        "font.size": 9.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#899aab",
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "pdf.fonttype": 42,
    }
)
x = np.linspace(0, 1, 501)
y = np.array([response(c) for c in x])
p = results()["tetrahedral_hypothesis"]
fig, (left, right) = plt.subplots(1, 2, figsize=(8.1, 3.24))
fig.subplots_adjust(left=0.071, right=0.97, bottom=0.20, top=0.84, wspace=0.32)
for ax in (left, right):
    ax.grid(axis="y", color="#dae3e6", linewidth=0.7)
    ax.set_axisbelow(True)
    ax.set_xlim(0, 1)
    ax.set_xticks(np.arange(0, 1.01, 0.25), ["0", "0.25", "0.5", "0.75", "1"])
    ax.tick_params(axis="both", length=3, pad=5)
    ax.set_xlabel("Reference correlation  c", labelpad=6)
left.set_title(
    "A    Bell correlation", loc="left", weight="bold", pad=10, fontsize=10.5
)
left.plot(x, y, color=orange, lw=2.2)
left.plot(x, x, color=teal, lw=1.7, ls="--")
left.plot([C, C], [C, response(C)], color=ink, linewidth=1)
for z, col in [(C, teal), (response(C), orange)]:
    left.plot(C, z, "o", markersize=5, color=col)
left.set_ylim(0, 1.02)
left.set_yticks(np.arange(0, 1.01, 0.25), ["0", "0.25", "0.5", "0.75", "1"])
left.text(0.045, 0.87, "Four scores", color=orange, weight="bold")
left.text(0.045, 0.76, "Born rule (dashed)", color=teal, weight="bold")
left.annotate(
    "CHSH settings",
    xy=(C, C - 0.012),
    xytext=(0.53, 0.34),
    fontsize=9,
    arrowprops={"arrowstyle": "-", "color": ink},
)
right.set_title(
    "B    Alice’s shift (percentage points)",
    loc="left",
    weight="bold",
    pad=10,
    fontsize=10.5,
)
delta = 50 * (y - x)
right.set_ylim(0, 5.0)
right.set_yticks(range(6))
right.fill_between(x, 0, delta, color=orange, alpha=0.085)
right.plot(x, delta, color=orange, lw=2.15)
right.plot(C, 100 * p["product_shift_at_CHSH"], "o", markersize=5, color=orange)
right.text(0.50, 2.45, "4.11 points", color=orange, weight="bold", ha="center")
right.annotate(
    "", xy=(C, 4.0), xytext=(0.52, 2.73), arrowprops={"arrowstyle": "-", "color": ink}
)
right.text(
    0.5, 0.34, "No-signaling requires zero", color=teal, ha="center", weight="bold"
)
right.plot(x, 0 * x, color=teal, ls="--", lw=2, clip_on=False)
for fmt in ["png", "pdf"]:
    fig.savefig(ROOT / "paper" / ("response." + fmt), dpi=200)
plt.close(fig)
