"""Numerical slices of the normalized swallowtail intensity."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import json

ink = "#16304A"
green = "#00685E"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
    }
)
cmap = LinearSegmentedColormap.from_list(
    "transport", ["#f0f3f6", "#a5d3d1", "#2c8988", "#0b4659", "#14223f"]
)
data = json.load(open("peaks.json"))
fig, axes = plt.subplots(1, 2, figsize=(8.9, 2.4), layout="constrained", sharey=True)
for row, ax in zip(data, axes):
    a, b, c = np.array(row[:3]) / 1e15
    x = np.linspace(-5, 5, 768, endpoint=False) + 0.21j
    B = np.linspace(-2.9, 2.9, 438)
    C = np.linspace(-0.8, 3.4, 310)
    Z = np.exp(1j * np.outer(C, x)) @ (
        np.exp(1j * (x**5 / 5 + a * x**3 / 3))[:, None]
        * np.exp(0.5j * np.outer(x * x, B))
    )
    Q = abs(Z * 10 / (768 * 2 * np.pi)) ** 2
    m = ax.imshow(
        Q,
        extent=[B.min(), B.max(), C.min(), C.max()],
        aspect="auto",
        cmap=cmap,
        vmin=0,
        vmax=0.4,
        origin="lower",
    )
    for v in set([b, -b]):
        ax.plot(v, c, marker="+", color="#FFB758", mew=1.7, ms=9)
    ax.set(
        xlabel="Quadratic control $b$", xticks=[-2, -1, 0, 1, 2], yticks=[0, 1, 2, 3]
    )
    ax.set_title("$a=%.4f$" % a, loc="left", fontweight="bold", fontsize=11)
axes[0].set_ylabel("Linear control $c$")
fig.colorbar(m, ax=axes, label="Intensity", ticks=[0, 0.1, 0.2, 0.3, 0.4])
fig.savefig("peaks.png", dpi=245)
