import matplotlib.pyplot as plt
import numpy as np
from geometry import *

style()
fig, axs = plt.subplots(1, 2, figsize=(10, 4.6))

# The frame of a boresight that looks down
empty(axs[0], "The boresight and its frame")
view, zero = View(axs[0], 210, 18), np.zeros(3)
zenith, azimuth = 125, 60
g, flat = direction(zenith, azimuth), direction(90, azimuth)
v, h = meridional_basis(zenith, azimuth)
e_zen, e_azi = -v, h  # Of the line of sight: the basis of the received radiation is (-e_zen, -e_azi)
view.fill([zero, 1.5 * flat, 1.5 * flat - 1.2 * UP, -1.2 * UP], FAINT, 0.35)
view.line([zero, 1.5 * flat], ls=":")
view.line([zero, 1.75 * g], ls="--")
view.arrow(zero, 0.9 * UP, MUTED, r"$\hat z$, up", (0, 0.10), 1.2)
view.arrow(zero, 0.8 * g, INK, r"$\hat g$", (-0.02, -0.14))
view.arrow(1.8 * g, 1.25 * g, K, r"$\hat k=-\hat g$", (0.32, 0.08), 2.6)
view.arrow(zero, 0.62 * e_zen, V, r"$\hat e_\mathrm{zen}$", (-0.10, -0.10))
view.arrow(zero, 0.62 * e_azi, H, r"$\hat e_\mathrm{azi}$", (0.16, -0.05))
view.arc(UP, g, 0.32, r"$\theta$", 1.4)
axs[0].plot(0, 0, "o", color=INK, ms=7)
axs[0].text(-0.08, 0.05, "sensor", ha="right", fontsize=11)

# The same frame as the sensor sees it, and rolled
ax, roll = axs[1], 25
empty(ax, r"Seen from the sensor, looking along $\hat g$")
s, c = np.sin(np.radians(roll)), np.cos(np.radians(roll))
arrow(ax, (0, 0), (0, -1), V, r"$\hat e_\mathrm{zen}$", (0, -0.14))
arrow(ax, (0, 0), (1, 0), H, r"$\hat e_\mathrm{azi}$", (0.17, 0))
arrow(ax, (0, 0), (s, -c), V, r"$\hat e_\mathrm{zen}'$", (0.09, -0.13), ls="--")
arrow(ax, (0, 0), (c, s), H, r"$\hat e_\mathrm{azi}'$", (0.17, 0.05), ls="--")
arrow(ax, (0, 0), (0, 0.72), V, r"$\hat v=-\hat e_\mathrm{zen}$", (0, 0.12), 1.6, ":")
arrow(ax, (0, 0), (-0.72, 0), H, r"$\hat h=-\hat e_\mathrm{azi}$", (-0.34, 0), 1.6, ":")
turn(ax, (0, 0), -90, -90 + roll, 0.55, r"$\chi$", 1.25)
along(ax, False)
ax.set(xlim=(-1.45, 1.3), ylim=(-1.25, 1.0))
fig.tight_layout()
