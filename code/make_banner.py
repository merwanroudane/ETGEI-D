"""Draw the README banner (docs/banner.png) from the released index.
Run: python code/make_banner.py ."""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
OUT = ROOT / "docs"
OUT.mkdir(exist_ok=True)

names = {f.name for f in font_manager.fontManager.ttflist}
FONT = next((f for f in ["Segoe UI", "Calibri", "DejaVu Sans"] if f in names), "DejaVu Sans")
plt.rcParams.update({"font.family": FONT})

BG0, BG1 = "#fffaf0", "#ffdf9e"
TXT, TXT2, GRID = "#1d2b45", "#5b6577", "#d9c49a"
ACC, FILL = "#c2410c", "#f47230"
COMP = [("W", "Weather", "#257de0", "white"), ("O", "Nuclear availability", "#f47230", "white"),
        ("D", "Demand dilution", "#00b894", "white"), ("S", "Structural", "#f2a600", "#1d2b45")]

p = pd.read_csv(ROOT / "index" / "etgei_d_panel.csv")
d = p[p["iso3"] == "PRT"].sort_values("year")
yr, X, M = d["year"].to_numpy(), d["X"].to_numpy(), d["M"].to_numpy()

fig = plt.figure(figsize=(8, 2.4), dpi=200)
bg = fig.add_axes([0, 0, 1, 1], zorder=-1)
bg.imshow(np.linspace(0, 1, 256)[None, :], cmap=matplotlib.colors.LinearSegmentedColormap.from_list("g", [BG0, BG1]),
          aspect="auto", extent=[0, 1, 0, 1])
bg.set_axis_off()
# soft sun behind the chart
yy, xx = np.mgrid[0:1:300j, 0:1:1000j]
r = np.hypot((xx - 0.86) * 3.33, (yy - 0.78) * 1.0)
sun = np.zeros(r.shape + (4,))
sun[..., :3] = matplotlib.colors.to_rgb("#ffc233")
sun[..., 3] = 0.55 * np.clip(1 - r / 0.75, 0, 1) ** 1.6
bg.imshow(sun, extent=[0, 1, 0, 1], aspect="auto", origin="lower")
bg.set_xlim(0, 1); bg.set_ylim(0, 1)

# ---------------- text block
fig.text(0.045, 0.80, "OPEN DATA  ·  206 ECONOMIES  ·  2000–2025", color=ACC, fontsize=6.6,
         fontweight="bold")
fig.text(0.043, 0.535, "ETGEI-D", color=TXT, fontsize=30, fontweight="bold")
fig.text(0.045, 0.43, "Energy Transition Gains Erosion Index and its decomposition", color=TXT, fontsize=9.2)

x0, y0 = 0.045, 0.235
for k, (s, lab, col, ink) in enumerate(COMP):
    fig.patches.append(FancyBboxPatch((x0, y0), 0.026, 0.083, boxstyle="round,pad=0,rounding_size=0.008",
                                      transform=fig.transFigure, facecolor=col, edgecolor="none"))
    fig.text(x0 + 0.013, y0 + 0.041, s, color=ink, fontsize=7, fontweight="bold", ha="center", va="center")
    t = fig.text(x0 + 0.033, y0 + 0.041, lab, color=TXT2, fontsize=6.6, va="center")
    fig.canvas.draw()
    w = t.get_window_extent().transformed(fig.transFigure.inverted()).width
    x0 += 0.033 + w + 0.022
fig.text(0.045, 0.09, "Clean-share drawdown = W + O + D + S  ·  Ember yearly electricity data  ·  "
         "EU Renewable Energy Directive normalisation", color=TXT2, fontsize=5.6)

# ---------------- motif: Portugal clean share, running peak and drawdown
ax = fig.add_axes([0.665, 0.2, 0.305, 0.6])
ax.set_facecolor("none")
ax.fill_between(yr, X, M, color=FILL, alpha=0.38, lw=0, label="drawdown (ETGEI)")
ax.plot(yr, M, color="#8a7a5c", lw=1.0, ls=(0, (3, 2)), label="running peak")
ax.plot(yr, X, color=TXT, lw=1.6, solid_capstyle="round", label="clean share")
ax.set_xlim(yr.min(), yr.max() + 0.3)
ax.set_ylim(10, 92)
for s_ in ["top", "right", "left"]:
    ax.spines[s_].set_visible(False)
ax.spines["bottom"].set_color(GRID)
ax.tick_params(colors=TXT2, labelsize=5.5, length=0)
ax.set_xticks([2005, 2015, 2025])
ax.set_yticks([])
ax.set_title("Portugal: clean share of generation (%)", color=TXT2, fontsize=6, loc="left", pad=13)
h, l = ax.get_legend_handles_labels()
order = [2, 1, 0]
ax.legend([h[i] for i in order], [l[i] for i in order], loc="lower left", bbox_to_anchor=(-0.02, 0.97), ncol=3,
          frameon=False, fontsize=5.4, labelcolor=TXT2, handlelength=1.6, columnspacing=1.2, borderaxespad=0)
ax.annotate("2017 drought", xy=(2017, 40.5), xytext=(2019.6, 22), color=ACC, fontsize=5.6, ha="center",
            arrowprops=dict(arrowstyle="-", color=ACC, lw=0.6, shrinkA=1, shrinkB=1))

fig.savefig(OUT / "banner.png", dpi=200, facecolor=BG0)
print("written", OUT / "banner.png", "font:", FONT)
