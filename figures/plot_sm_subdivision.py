"""Figure: tile BDC_SM 024022 (SA1232320) and its 4 children at level Z08.

    python figures/plot_sm_subdivision.py
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import gridgen  # noqa: E402

CODE = "SA1232320"
ACCENT = "#2a78d6"
ACCENT_FILL = "#d6e6f8"
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#9a9994"

geom, name = gridgen.read_limit(gridgen.DEFAULT_LIMIT)
grid = gridgen.QuadGrid.from_extent(geom.bounds, prefix=name, finer=1)
col, row, level = grid.decode(CODE)
size = grid.tile_size(level)
x0, y0, _, _ = grid.tile_bounds(col, row, level)
km = lambda v: v / 1000.0  # noqa: E731


def dimension(ax, x, y, length, axis, inset, fontsize=8.5):
    """Dimension line with arrows along a tile side, starting at (x, y) =
    lower-left corner (km), offset `inset` km into the tile (negative =
    outside, below/left)."""
    if axis == "x":
        p0, p1 = (x, y + inset), (x + length, y + inset)
        txt, rot = (x + length / 2, y + inset), 0
    else:
        p0, p1 = (x + inset, y), (x + inset, y + length)
        txt, rot = (x + inset, y + length / 2), 90
    ax.annotate("", xy=p1, xytext=p0, zorder=5,
                arrowprops=dict(arrowstyle="<|-|>", color=INK_2, lw=0.8,
                                shrinkA=0, shrinkB=0, mutation_scale=7))
    ax.text(*txt, f"{length:g} km", ha="center", va="center", rotation=rot,
            fontsize=fontsize, color=INK_2, zorder=6,
            bbox=dict(boxstyle="square,pad=0.15", facecolor="white",
                      edgecolor="none"))

fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(11, 5.4),
                                 gridspec_kw={"wspace": 0.28})

# (a) 3x3 neighbourhood at the SM level (Z07)
for dr in (-1, 0, 1):
    for dc in (-1, 0, 1):
        c, r = col + dc, row + dr
        xmin, ymin, xmax, ymax = grid.tile_bounds(c, r, level)
        target = dc == 0 and dr == 0
        ax_a.add_patch(Rectangle((km(xmin), km(ymin)), km(size), km(size),
                                 facecolor=ACCENT_FILL if target else "white",
                                 edgecolor=ACCENT if target else GRID,
                                 linewidth=2.2 if target else 0.8,
                                 zorder=3 if target else 2))
        cx, cy = km(xmin + size / 2), km(ymin + size / 2)
        ax_a.text(cx, cy + 9, f"BDC_SM\n{grid.bdc_tile(c, r, level)}", ha="center",
                  va="center", fontsize=8.5, color=INK if target else INK_2,
                  fontweight="bold" if target else "normal", zorder=4)
        ax_a.text(cx, cy - 22, grid.code(c, r, level), ha="center", va="center",
                  fontsize=8.5, family="monospace",
                  color=ACCENT if target else INK_2,
                  fontweight="bold" if target else "normal", zorder=4)

dimension(ax_a, km(x0), km(y0), km(size), "x", inset=-8)
dimension(ax_a, km(x0), km(y0), km(size), "y", inset=-8)

ax_a.set_xlim(km(x0 - size), km(x0 + 2 * size))
ax_a.set_ylim(km(y0 - size), km(y0 + 2 * size))
ax_a.set_title(f"(a) Level Z07 (= BDC_SM, {km(size):g} km tiles)",
               fontsize=11, color=INK, loc="left")

# (b) the 4 children at level Z08
child = size / 2
for d, label in gridgen.QUAD_DIRS.items():
    c = col * 2 + (int(d) & 1)
    r = row * 2 + (int(d) >> 1)
    xmin, ymin, _, _ = grid.tile_bounds(c, r, level + 1)
    ax_b.add_patch(Rectangle((km(xmin), km(ymin)), km(child), km(child),
                             facecolor="white", edgecolor=GRID, linewidth=0.9))
    cx, cy = km(xmin + child / 2), km(ymin + child / 2)
    ax_b.text(cx, cy + 6, grid.code(c, r, level + 1), ha="center", va="center",
              fontsize=10, family="monospace", color=INK, fontweight="bold")
    ax_b.text(cx, cy - 8, f"digit {d} = {label}", ha="center", va="center",
              fontsize=9, color=INK_2)
for i in (0, 1):
    dimension(ax_b, km(x0 + i * child), km(y0), km(child), "x", inset=-5, fontsize=9)
    dimension(ax_b, km(x0), km(y0 + i * child), km(child), "y", inset=-5, fontsize=9)
ax_b.add_patch(Rectangle((km(x0), km(y0)), km(size), km(size), fill=False,
                         edgecolor=ACCENT, linewidth=2.2, zorder=3))
pad = size * 0.10
ax_b.set_xlim(km(x0 - pad), km(x0 + size + pad))
ax_b.set_ylim(km(y0 - pad), km(y0 + size + pad))
ax_b.set_title(f"(b) {CODE} split into level Z08 ({km(child):g} km tiles)",
               fontsize=11, color=INK, loc="left")

for ax in (ax_a, ax_b):
    ax.set_aspect("equal")
    ax.grid(False)
    ax.tick_params(labelsize=8, colors=INK_2)
    for s in ax.spines.values():
        s.set_color(GRID)
    ax.set_xlabel("Easting (km, BDC Albers / EPSG:10857)", fontsize=9, color=INK_2)
ax_a.set_ylabel("Northing (km)", fontsize=9, color=INK_2)

# connect the tile's band (right edge of (a)) to the zoomed frame in (b),
# without crossing the labels of the right-hand column
for ya, yb in ((y0 + size, y0 + size + pad), (y0, y0 - pad)):
    fig.add_artist(ConnectionPatch((km(x0 + 2 * size), km(ya)), (km(x0 - pad), km(yb)),
                                   "data", "data", axesA=ax_a, axesB=ax_b,
                                   color=ACCENT, linewidth=0.8, linestyle="--"))

out = ROOT / "figures" / "sm_024022_subdivision"
fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
print(out.with_suffix(".png"))
