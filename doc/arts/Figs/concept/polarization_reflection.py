import matplotlib.pyplot as plt
import numpy as np
from geometry import *

style()
fig, ax = plt.subplots(figsize=(7, 4.6))
empty(ax)
tilt, theta_1, index = 14, 48, 1.8
theta_2 = np.degrees(np.arcsin(np.sin(np.radians(theta_1)) / index))


def at(angle):
    """The unit vector at an angle [deg] clockwise from the normal of the surface element"""
    a = np.radians(angle - tilt)
    return np.array([np.sin(a), np.cos(a)])


def angle(a):
    """The same angle, counterclockwise from the x axis"""
    return 90 + tilt - a


n, along_surface = at(0), at(90)
corners = [-1.25 * along_surface, 1.25 * along_surface, 1.25 * along_surface - 0.75 * n, -1.25 * along_surface - 0.75 * n]
ax.fill(*np.array(corners).T, color=FAINT, alpha=0.35, lw=0)
ax.plot(*np.array(corners[:2]).T, color=INK, lw=1.6)

arrow(ax, (0, 0), 1.0 * n, MUTED, r"$\hat n$", 0.10 * n, 1.4)
ax.plot(*np.array([(0, 0), -0.7 * n]).T, color=MUTED, lw=1, ls=":")
start, end = 1.3 * at(-theta_1), 1.3 * at(theta_1)
arrow(ax, start, (0, 0), K, lw=2.6)
arrow(ax, (0, 0), end, K, r"$\hat k_\mathrm{out}$", 0.13 * at(theta_1), 2.6)
ax.text(*(start + 0.13 * at(-theta_1)), r"$\hat k_\mathrm{in}$", ha="center", va="center", fontsize=15)
arrow(ax, (0, 0), 0.72 * at(180 - theta_2), K, lw=1.4, ls=":")

turn(ax, (0, 0), angle(0), angle(-theta_1), 0.42, r"$\theta_1$", 1.28)
turn(ax, (0, 0), angle(0), angle(theta_1), 0.42, r"$\theta_1$", 1.28)
turn(ax, (0, 0), angle(180), angle(180 - theta_2), 0.40, r"$\theta_2$", 1.32)

# s points out of the page and p = s x k
for foot, k, name in ((0.72 * start, at(180 - theta_1), "in"), (0.72 * end, at(theta_1), "out")):
    p = np.array([-k[1], k[0]])
    arrow(ax, foot, foot + 0.42 * p, V, rf"$\hat p_\mathrm{{{name}}}$", 0.12 * p)
    along(ax, False, H, 0.045, foot)
    ax.text(*(foot - 0.14 * p), r"$\hat s$", ha="center", va="center", fontsize=15)
ax.text(*(-1.12 * along_surface + 0.10 * n), "$n_1$", ha="center", va="center", fontsize=15)
ax.text(*(-1.12 * along_surface - 0.12 * n), "$n_2$", ha="center", va="center", fontsize=15)
