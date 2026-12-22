import matplotlib.pyplot as plt
import numpy as np
from geometry import *

style()
fig, axs = plt.subplots(1, 3, figsize=(11, 4), width_ratios=[1, 1, 0.85])

zero, azimuth = np.zeros(3), 65
for ax, zenith, title in ((axs[0], 50, "A ray that goes up"), (axs[1], 130, "A ray that goes down")):
    empty(ax, title)
    view = View(ax, 215, 22)
    k, (v, h) = direction(zenith, azimuth), meridional_basis(zenith, azimuth)
    flat, side = direction(90, azimuth), np.sign(k[2])
    view.fill([-EAST - NORTH, EAST - NORTH, EAST + NORTH, -EAST + NORTH], FAINT, 0.25)
    view.fill([zero, 1.35 * flat, 1.35 * flat + 1.15 * side * UP, 1.15 * side * UP], K, 0.10)
    view.line([zero, 1.35 * flat], ls=":")
    view.arrow(zero, 1.25 * UP, MUTED, r"$\hat z$, up", (0, 0.11), 1.2)
    view.arrow(zero, NORTH, MUTED, "north", (0, 0.11), 1.2, size=11)
    view.arrow(zero, EAST, MUTED, "east", (0.14, -0.08), 1.2, size=11)
    view.arc(UP, k, 0.42, r"$\theta$")
    view.arc(NORTH, flat, 0.62, r"$\alpha$", 1.22 if side > 0 else 0.75)
    view.arrow(zero, 1.25 * k, K, r"$\hat k$", (0.11, 0.09 * side), 2.6)
    view.arrow(0.75 * k, 0.75 * k + 0.6 * v, V, r"$\hat v$", (0.02, 0.12))
    view.arrow(0.75 * k, 0.75 * k + 0.6 * h, H, r"$\hat h$", (0.10, -0.08))

ax, psi = axs[2], 28
empty(ax, r"A change of basis, seen along $\hat k$")
s, c = np.sin(np.radians(psi)), np.cos(np.radians(psi))
arrow(ax, (0, 0), (0, 1), V, r"$\hat v$", (0, 0.13))
arrow(ax, (0, 0), (1, 0), H, r"$\hat h$", (0.13, 0))
arrow(ax, (0, 0), (s, c), V, r"$\hat v'$", (0.08, 0.12), ls="--")
arrow(ax, (0, 0), (c, -s), H, r"$\hat h'$", (0.12, -0.08), ls="--")
turn(ax, (0, 0), 90, 90 - psi, 0.55, r"$\psi$", 1.25)
along(ax, True)
ax.text(-0.17, -0.08, r"$\hat k$", ha="center", va="center", fontsize=15)
ax.set(xlim=(-0.4, 1.3), ylim=(-0.7, 1.3))
fig.tight_layout()
