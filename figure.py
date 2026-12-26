"""Illustrative discrete design densities, independent of the certificate."""

import numpy as np
import matplotlib.pyplot as plt
from fit import solve

a, b, c, d = "#16304a", "#00685e", "#bd4c28", "#dfebef"
fig, ax = plt.subplots(1, 2, figsize=(10.2, 3.4), dpi=180)
for p in ax:
    p.spines[:].set_visible(False)
    p.tick_params(length=0, labelcolor=a, labelsize=9, pad=6)
    p.grid(axis="y", color=d)
    p.set_axisbelow(True)
    p.set_xlabel("Mean occupation  x", color=a, fontsize=10, labelpad=5)
ax[0].axhline(1, color=c, ls="--", lw=1.5, label="Equal rates")
ax[1].axhline(
    np.sqrt(0.7154029 / 0.15188), color=c, ls="--", lw=1.5, label="Profile prediction"
)
for n, color, mark in [(48, "#839bb0", "s"), (192, b, "o")]:
    x, density, _ = solve(n)
    ax[0].plot(
        x, density, marker=mark, ms=2.5, lw=1, color=color, label=f"{n} intervals"
    )
    idx = x <= 0.1
    ax[1].plot(
        x[idx],
        density[idx] / np.sqrt(x[idx]),
        marker=mark,
        ms=3,
        lw=1,
        color=color,
        label=f"{n} intervals",
    )
ax[0].set_title(
    "A    Fitted density of sites",
    loc="left",
    fontweight="bold",
    color=a,
    fontsize=12,
    pad=10,
)
ax[1].set_title(
    "B    Density divided by √x",
    loc="left",
    fontweight="bold",
    color=a,
    fontsize=12,
    pad=10,
)
ax[0].set_ylim(0, 1.5)
ax[0].legend(frameon=False, loc="lower center", fontsize=9)
ax[1].legend(frameon=False, loc="lower right", fontsize=9)
fig.tight_layout(pad=1.3, w_pad=3.2)
fig.savefig("mesh.png")
