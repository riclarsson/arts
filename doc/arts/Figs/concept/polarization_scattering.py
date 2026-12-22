import matplotlib.pyplot as plt
import numpy as np
from geometry import *

style()
fig, ax = plt.subplots(figsize=(6.4, 5))
empty(ax)
view = View(ax, 180, 25)
ax.add_patch(plt.Circle((0, 0), 1, fc=FAINT, alpha=0.18, lw=0))
ax.add_patch(plt.Circle((0, 0), 1, fill=False, ec=FAINT, lw=1.2))
equator = np.array([direction(90, a) for a in np.linspace(90, 270, 90)])
view.line(equator, FAINT)

at_in, at_out = (98, 138), (58, 212)
k_in, k_out = direction(*at_in), direction(*at_out)
N = np.cross(k_in, k_out)
N /= np.linalg.norm(N)

for k in (k_in, k_out):
    view.line(great_circle(UP, k), MUTED, 1.2, "--")
view.line(great_circle(k_in, k_out), K, 2.6)
ax.text(*(view(great_circle(k_in, k_out)[30]) + [0.0, -0.12]), r"$\Theta$", ha="center", va="center", fontsize=15)

length = 0.42
for k, at, name in ((k_in, at_in, "in"), (k_out, at_out, "out")):
    v, h = meridional_basis(*at)
    p = np.cross(N, k)
    view.arrow(k, k + length * v, V, rf"$\hat v_\mathrm{{{name}}}$", (0.12, 0.05))
    view.arrow(k, k + length * h, H, rf"$\hat h_\mathrm{{{name}}}$", (0.02, -0.11) if name == "in" else (-0.06, -0.08))
    view.arrow(k, k + length * p, INK, r"$\hat N\times\hat k_\mathrm{%s}$" % name, (-0.11, -0.10) if name == "in" else (-0.16, 0.08), 1.6, size=12)
    angle = lambda d: np.degrees(np.arctan2(*(view(k + d) - view(k))[::-1])) % 360
    start, end = (angle(v), angle(p)) if name == "in" else (angle(p), angle(v))
    turn(ax, view(k), start, end, 0.21, rf"$\psi_\mathrm{{{name}}}$", 1.45)
    ax.plot(*view(k), "o", color=K, ms=8, mec="white", mew=1.5, zorder=5)
    ax.text(*(view(k) + [0.08, -0.10]), rf"$\hat k_\mathrm{{{name}}}$", ha="center", va="center", fontsize=15)

ax.plot(*view(UP), "o", color=INK, ms=6, zorder=5)
ax.text(*(view(UP) + [0, 0.09]), r"$\hat z$", ha="center", va="center", fontsize=15)
ax.set(xlim=(-1.25, 1.25), ylim=(-1.05, 1.12))
