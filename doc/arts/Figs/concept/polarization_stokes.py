import matplotlib.pyplot as plt
import numpy as np
from geometry import *

# The field components (E_v, E_h) of each fully polarized state
s = np.sqrt(0.5)
states = {
    "$Q=I$": (1, 0),
    "$Q=-I$": (0, 1),
    "$U=I$": (s, s),
    "$U=-I$": (s, -s),
    "$V=I$": (1j * s, s),
    "$V=-I$": (-1j * s, s),
}

style()
fig, axs = plt.subplots(1, 6, figsize=(11, 2.3))
phase = np.exp(-2j * np.pi * np.linspace(0, 1, 100))
for ax, (title, (Ev, Eh)) in zip(axs, states.items()):
    empty(ax, title)
    ax.axhline(0, color=FAINT, lw=1)
    ax.axvline(0, color=FAINT, lw=1)
    x, y = (Eh * phase).real, (Ev * phase).real
    ax.plot(x, y, color=K, lw=2.2)
    if title.startswith("$V"):
        for i in (12, 62):
            ax.annotate("", (x[i + 1], y[i + 1]), (x[i], y[i]), arrowprops=dict(arrowstyle="-|>", color=K, lw=2.2, mutation_scale=16))
    else:
        for i in (0, 50):
            arrow(ax, (0, 0), (x[i], y[i]), K)
    ax.text(0.10, 1.16, r"$\hat v$", ha="center", va="center", fontsize=13)
    ax.text(1.32, 0.02, r"$\hat h$", ha="center", va="center", fontsize=13)
    ax.set(xlim=(-1.15, 1.45), ylim=(-1.15, 1.3))
fig.tight_layout()
