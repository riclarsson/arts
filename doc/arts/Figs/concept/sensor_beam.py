import matplotlib.pyplot as plt
import numpy as np
from geometry import *
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from pyarts3.arts import IrregularSphericalGrid, sensors
from pyarts3.plots.common import antenna_offsets

std = 0.5  # [deg]
largest = 0.13
cmap = LinearSegmentedColormap.from_list("weight", ["#eef6ff", "#84b9f3", "#257de0", "#0d366b"])


def edges(x):
    """The borders of the cells around samples"""
    middle = (x[1:] + x[:-1]) / 2
    return np.concatenate([[x[0] - (middle[0] - x[0])], middle, [x[-1] + (x[-1] - middle[-1])]])


# Rings.  The page has the azimuth offsets to the right and the zenith offsets downwards
zen, n = std * np.linspace(0, 3, 5), 8
rings = sensors.GaussianAntenna(zen, std, n)
e, half = edges(zen), 180 / n
cells = [[(e[1] * np.sin(t), e[1] * np.cos(t)) for t in np.linspace(0, 2 * np.pi, 60)]]
for inner, outer in zip(e[1:-1], e[2:]):
    for a in 360 / n * np.arange(n):
        t = np.radians(np.linspace(a - half, a + half, 12))
        cells.append([(-r * np.sin(s), -r * np.cos(s)) for r, side in ((inner, t), (outer, t[::-1])) for s in side])

# Rectangle
zen, azi = std * np.linspace(-3, 3, 13), std * np.linspace(-3, 3, 5)
rectangle = sensors.GaussianRectangularAntenna(zen, azi, std)
z, a = edges(zen), edges(azi)
boxes = [[(a[j], -z[i]), (a[j + 1], -z[i]), (a[j + 1], -z[i + 1]), (a[j], -z[i + 1])] for i in range(zen.size) for j in range(azi.size)]

# Irregular directions
rng = np.random.default_rng(3)
r = np.repeat([0, 0.8, 1.7, 3.0], [1, 6, 10, 13])
t = np.concatenate([2 * np.pi * np.arange(m) / m for m in (1, 6, 10, 13)]) + 0.4 * r
latlon = std * (np.column_stack([r * np.sin(t), r * np.cos(t)]) + rng.normal(0, 0.1, (r.size, 2)))
grid = IrregularSphericalGrid(latlon)
irregular = sensors.IrregularAntennaPattern.from_gain(grid, np.exp(-0.5 * np.sum((latlon / std) ** 2, axis=1)), points=4)
triangles = [[(latlon[i, 1], -latlon[i, 0]) for i in corners] for corners in np.asarray(grid.triangles)]

style()
fig, axs = plt.subplots(1, 3, figsize=(11, 4.1), sharex=True, sharey=True, layout="constrained")
for ax, title, antenna, shapes in zip(axs, ("Rings", "Rectangle", "Irregular directions"), (rings, rectangle, irregular), (cells, boxes, triangles)):
    zen, azi, weight = antenna_offsets(antenna, 1e9)
    x, y = azi / std, -zen / std
    shapes = [np.array(s) / std for s in shapes]
    if antenna is irregular:
        ax.add_collection(PolyCollection(shapes, facecolors="none", edgecolors=MUTED, lw=0.8))
    else:
        # The sample of each cell is the one closest to its middle
        middle = np.array([(s.min(0) + s.max(0)) / 2 for s in shapes])
        sample = np.argmin(np.hypot(middle[:, :1] - x, middle[:, 1:] - y), axis=1)
        ax.add_collection(PolyCollection(shapes, array=weight[sample], cmap=cmap, clim=(0, largest), edgecolors="white", lw=1.2))
    points = ax.scatter(x, y, c=weight, cmap=cmap, vmin=0, vmax=largest, s=42, edgecolors=INK, linewidths=0.8, zorder=3)
    for radius in (1, 2, 3):
        ax.add_patch(plt.Circle((0, 0), radius, fill=False, ec=INK, lw=0.8, ls=":"))
    ax.set(aspect="equal", xlim=(-3.9, 3.9), ylim=(-3.6, 3.6), xticks=(-2, 0, 2), yticks=(-2, 0, 2), yticklabels=("2", "0", "−2"))
    ax.set_title(title, fontsize=12)
    ax.set_xlabel(r"Offset along $\hat e_\mathrm{azi}$ [$\sigma$]", color=MUTED)
    ax.spines[:].set_color(FAINT)
    ax.tick_params(colors=MUTED)
axs[0].set_ylabel(r"Offset along $\hat e_\mathrm{zen}$ [$\sigma$]", color=MUTED)
bar = fig.colorbar(points, ax=axs, shrink=0.8, pad=0.02)
bar.set_label("Weight of the sample $b_g$", color=MUTED)
bar.outline.set_visible(False)
bar.ax.tick_params(colors=MUTED)
