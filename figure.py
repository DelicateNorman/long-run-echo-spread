"""Compare degree-two variation coefficients. The plot is illustrative."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from check import A, B, C

p = np.linspace(0, 0.40, 501)
deterministic = float(C(2, 0)) + 2 * sum(float(C(2, i)) * p**i for i in range(1, 41))
wall = -0.2 + sum(float(A(2, i)) * p**i for i in range(1, 41))
ret = sum(float(B(2, i)) * p**i for i in range(41))
f = 9 / 8
long = (
    f - p * deterministic / (1 - p * p) + 2 / (1 + p) * wall**2 / (1 - (1 - p) * ret)
) / f
two = ((1 + p) * f + (1 - p) / 25 - p * 9 / 2) / ((1 + p) * f)
fig, ax = plt.subplots(figsize=(8.8, 2.85))
fig.subplots_adjust(left=0.085, right=0.98, top=0.90, bottom=0.23)
ink = "#173048"
ax.axhline(0, color=ink, lw=0.85)
ax.axvspan(0.125, 0.25, color="#f0f4f7", zorder=-2)
for y, c, label, z in [
    (long, "#08746F", "Long run", 0.1693601007438),
    (two, "#B44A24", "Two flights", 233 / 683),
]:
    ax.plot(p, y, color=c, lw=2.3, label=label)
    ax.scatter([z], [0], facecolor="white", edgecolor=c, s=36, linewidth=1.6, zorder=4)
    ax.annotate(
        f"{z:.4f}",
        (z, 0),
        xytext=(4, 10),
        textcoords="offset points",
        color=c,
        weight="bold",
    )
ax.set(
    xlim=(0, 0.4),
    ylim=(-1.02, 1.15),
    xticks=[0, 0.05, 0.1, 0.125, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4],
    xticklabels=["0", ".05", ".10", "1/8", ".15", ".20", "1/4", ".30", ".35", ".40"],
    xlabel="Specular probability",
    ylabel="Relative quadratic term",
)
ax.set_axisbelow(True)
ax.grid(axis="y", color="#dde6ea", lw=0.6)
ax.spines[["right", "top"]].set_visible(False)
ax.spines[["bottom", "left"]].set_color("#86949C")
ax.tick_params(length=0, pad=5, labelsize=9, colors=ink)
ax.legend(frameon=False, ncol=2, loc="upper right", fontsize=10)
fig.savefig(Path(__file__).with_name("threshold.png"), dpi=220)
