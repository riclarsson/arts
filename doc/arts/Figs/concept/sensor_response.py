import matplotlib.pyplot as plt
import numpy as np
from geometry import *

zenith, azimuth = 172, 0  # The boresight, 8 degrees from the nadir
g = direction(zenith, azimuth)
v, h = meridional_basis(zenith, azimuth)
e_zen, e_azi = -v, h
v, h = -e_zen, -e_azi


def page(d):
    """The offsets [deg] of a direction, seen from the sensor"""
    return np.degrees([np.arctan2(d @ e_azi, d @ g), -np.arcsin(d @ e_zen)])


def carry(d, x):
    """The vector x across the boresight carried along the great circle to d"""
    return x - (x @ d) / (1 + g @ d) * (g + d)


style()
fig, ax = plt.subplots(figsize=(6.4, 5.4))
empty(ax)
nadir = page(-UP)
for a in np.arange(0, 360, 15):
    ax.plot(*np.array([page(direction(z, a)) for z in np.linspace(161, 180, 40)]).T, color=FAINT, lw=0.8, zorder=0)
ax.plot(*nadir, "o", color=MUTED, ms=5)
ax.text(nadir[0] + 0.3, nadir[1] - 0.45, "nadir", ha="left", va="top", color=MUTED, fontsize=11)

length = 2.2
for x in (-5, 0, 5):
    for y in (-4, 0, 4):
        q, p = np.radians([x, -y])
        d = np.cos(p) * np.cos(q) * g + np.cos(p) * np.sin(q) * e_azi + np.sin(p) * e_zen
        z, a = np.degrees([np.arccos(d[2]), np.arctan2(d[0], d[1])])
        start = page(d)
        carried = np.array([carry(d, v) @ e_azi, -carry(d, v) @ e_zen])
        # The radiation received along d propagates along -d, and its v is minus the direction of growing zenith angle
        t, b = np.radians([z, a])
        vd = -np.array([np.cos(t) * np.sin(b), np.cos(t) * np.cos(b), -np.sin(t)])
        meridional = np.array([vd @ e_azi, -vd @ e_zen])
        arrow(ax, start, start + length * meridional, MUTED, lw=1.4, ls="--")
        arrow(ax, start, start + length * carried, V)
        ax.plot(*start, "o", color=INK if (x, y) == (0, 0) else K, ms=7 if (x, y) == (0, 0) else 5, zorder=5)
        if (x, y) == (5, 0):
            ends = [np.degrees(np.arctan2(w[1], w[0])) for w in (carried, meridional)]
            turn(ax, start, *ends, 1.6, r"$\psi_d$", 1.45)
            ax.text(start[0] + 0.5, start[1] - 0.3, r"$\hat d$", fontsize=14, va="center")
            ax.text(*(start + length * meridional + [0.65, 0.2]), r"$\hat v_d$", ha="center", va="center", fontsize=14)
            ax.text(*(start + length * carried + [-0.75, -0.1]), r"$\mathbf{R}\hat v$", ha="center", va="center", fontsize=14)
ax.text(0.4, -0.35, r"$\hat g$", fontsize=14, va="center")
ax.set(xlim=(-8.5, 8.5), ylim=(-9.5, 7.2))
