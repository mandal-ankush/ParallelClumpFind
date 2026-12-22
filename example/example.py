"""Make a synthetic turbulent cloud, find its clumps on 4 processes and plot them.

Run from anywhere after `make`: python3 example/example.py
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "tests"))
from test_clumpfind import run, turbulent

n, threshold = 128, 150
rho = turbulent((n, n, n), seed=7)
clump = run(rho, nproc=4, dens_th=threshold, min_cell=200)
print(f"{clump.max()} clumps, {(clump > 0).mean():.1%} of the volume")

# shuffled colors, so that neighboring clumps are easy to tell apart
hue = np.random.default_rng(3).permutation(clump.max())/clump.max()
colors = plt.cm.hsv(hue)*[0.85, 0.85, 0.85, 1]
image = np.ones((n, n, 4))
cut = clump[n//2]
image[cut > 0] = colors[cut[cut > 0] - 1]

fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.6), layout="constrained")
shown = left.imshow(np.log10(rho[n//2]), origin="lower", cmap="magma")
left.contour(rho[n//2], [threshold], colors="white", linewidths=0.6)
left.set_title("Density slice (white line: threshold)")
fig.colorbar(shown, ax=left, label="log density")
right.imshow(image, origin="lower", interpolation="nearest")
right.set_title("Clumps found in the same slice")
for ax in (left, right):
    ax.set_xlabel("x [cells]")
    ax.set_ylabel("y [cells]")
fig.savefig(os.path.join(here, "clumps.png"), dpi=130)
