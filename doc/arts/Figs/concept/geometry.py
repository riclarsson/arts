"""Drawing helpers of the concept figures.

A direction has the same colour in every figure: the propagation is blue,
vertical polarization orange and horizontal polarization green.
"""

import matplotlib.pyplot as plt
import numpy as np

K, V, H = "#257de0", "#f47230", "#00b894"
INK, MUTED, FAINT = "#191919", "#666666", "#c9c9c9"
EAST, NORTH, UP = np.eye(3)


def style():
    """The fonts of the figures.  Call it first in each, as each figure starts from the default settings."""
    plt.rcParams.update({"mathtext.fontset": "cm", "text.color": INK})


def direction(zenith, azimuth):
    """The unit vector [east, north, up] of a zenith angle and an azimuth [deg]"""
    z, a = np.radians([zenith, azimuth])
    return np.array([np.sin(z) * np.sin(a), np.sin(z) * np.cos(a), np.cos(z)])


def meridional_basis(zenith, azimuth):
    """The basis (v, h) of a ray that propagates along a direction [deg]"""
    a = np.radians(azimuth)
    h = np.array([np.cos(a), -np.sin(a), 0.0])
    return np.cross(h, direction(zenith, azimuth)), h


def great_circle(a, b, n=60):
    """Unit vectors on the great circle from the unit vector a to b"""
    angle = np.arccos(np.clip(a @ b, -1, 1))
    t = np.linspace(0, 1, n)[:, None]
    return (np.sin((1 - t) * angle) * a + np.sin(t * angle) * b) / np.sin(angle)


def empty(ax, title=None):
    """Remove the axes around a drawing"""
    ax.set_aspect("equal")
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=12, pad=20)


def arrow(ax, start, end, color, label=None, at=(0, 0), lw=2.2, ls="-", size=15):
    """An arrow between two points of the page, with a label at an offset from its end"""
    ax.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, ls=ls, shrinkA=0, shrinkB=0, mutation_scale=14))
    ax.update_datalim([start, end])
    if label:
        ax.text(end[0] + at[0], end[1] + at[1], label, ha="center", va="center", fontsize=size)


def turn(ax, centre, start, end, radius, label=None, at=1.3, color=INK):
    """An arrow along the arc between two angles [deg], counterclockwise from the x axis"""
    t = np.radians(np.linspace(start, end, 50))
    x, y = centre[0] + radius * np.cos(t), centre[1] + radius * np.sin(t)
    ax.plot(x[:-6], y[:-6], color=color, lw=1)
    ax.annotate("", (x[-1], y[-1]), (x[-8], y[-8]), arrowprops=dict(arrowstyle="-|>", color=color, lw=1, shrinkA=0, shrinkB=0, mutation_scale=9))
    if label:
        m = np.radians((start + end) / 2)
        ax.text(centre[0] + at * radius * np.cos(m), centre[1] + at * radius * np.sin(m), label, ha="center", va="center", fontsize=14)


def along(ax, away, color=K, radius=0.055, centre=(0, 0)):
    """The sign of a direction into the page, or out of it"""
    ax.add_patch(plt.Circle(centre, radius, fc="white", ec=color, lw=2, zorder=5))
    if away:
        d = radius / np.sqrt(2)
        for s in (1, -1):
            ax.plot(centre[0] + np.array([-d, d]), centre[1] + s * np.array([-d, d]), color=color, lw=1.6, zorder=6)
    else:
        ax.plot(*centre, "o", color=color, ms=4, zorder=6)


class View:
    """A view of the local east-north-up frame from an azimuth, clockwise from north, and an elevation [deg]"""

    def __init__(self, ax, azimuth, elevation):
        self.ax = ax
        self.towards = direction(90 - elevation, azimuth)
        self.right = np.cross(UP, self.towards)
        self.right /= np.linalg.norm(self.right)
        self.up = np.cross(self.towards, self.right)

    def __call__(self, p):
        return np.array([np.dot(p, self.right), np.dot(p, self.up)]).T

    def arrow(self, start, end, *args, **kwargs):
        arrow(self.ax, self(start), self(end), *args, **kwargs)

    def line(self, points, color=MUTED, lw=1.0, ls="-", **kwargs):
        self.ax.plot(*self(np.array(points)).T, color=color, lw=lw, ls=ls, **kwargs)

    def fill(self, points, color, alpha):
        self.ax.fill(*self(np.array(points)).T, color=color, alpha=alpha, lw=0)

    def arc(self, a, b, radius, label, at=1.3):
        """The angle between two unit vectors"""
        points = radius * great_circle(a, b)
        self.line(points, INK)
        self.ax.text(*self(at * points[len(points) // 2]), label, ha="center", va="center", fontsize=14)
