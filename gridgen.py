#!/usr/bin/env python3
"""
gridgen.py — hierarchical (quadtree) grid generator compatible with the BDC.

WHAT THIS SCRIPT DOES
---------------------
Generates a quadtree hierarchical grid in the Brazil Data Cube (BDC)
projection (Albers Equal Area for Brazil, labelled EPSG 10857), covering the
area of a limit vector — by default the Equi7Grid South America (SA) zone
(Limits/equi7_sa_zone.gpkg). Only the BBOX of the limit, projected to the BDC
Albers, sets the extent; the grid may extend past that bbox (tiles are always
whole).

BDC COMPATIBILITY GUARANTEE
---------------------------
Three quadtree levels are geometrically IDENTICAL to the official BDC_LG_V2,
BDC_MD_V2 and BDC_SM_V2 grids (same vertices, same origin):

    LG = 40 m x 10560 px = 422400 m
    MD = 20 m x 10560 px = 211200 m
    SM = 10 m x 10560 px = 105600 m

This works because the quadtree root tile is anchored on a vertex of the
official LG lattice (origin BDC_ORIGIN) and has side LG x 2^k. Each split by 2
therefore lands exactly on the LG lattice, and then on MD and SM (LG/2, LG/4).

LEVELS
------
    Z00            1 root tile (side LG x 2^k, smallest k that covers the bbox)
    Z01 .. Z(k-1)  intermediate levels (each splits the previous one 2x2)
    Z(k)_LG        identical to BDC_LG_V2
    Z(k+1)_MD      identical to BDC_MD_V2
    Z(k+2)_SM      identical to BDC_SM_V2
    Z(k+3)...      optional finer levels (--finer N: 5 m, 2.5 m, ...)

For the Equi7 SA limit, k = 5 (root of 32 x 32 LG tiles = 13516.8 km), so
LG = Z05, MD = Z06, SM = Z07.

TILE NAMING (quadkey)
---------------------
Code = zone prefix + quadkey, 1 digit (0-3) per level below the root:

    0 = NW   1 = NE
    2 = SW   3 = SE

    SA            <- root (Z00)
    SA2           <- Z01, south-west quadrant of the root
    SA03311       <- Z05 (LG), same tile as BDC_LG_V2 "000002"
    SA0331123     <- Z07 (SM)

The quadkey length is the level; the parent is the code without its last
digit; containment is a prefix match ("SA0331123".startswith("SA03311")). On
the LG/MD/SM levels the `bdc_tile` attribute also stores the official BDC
name ("hhhvvv") when the tile exists in the original scheme (indices 0..999).

DEPENDENCIES
------------
    pip install geopandas shapely pyproj

USAGE
-----
    python gridgen.py                               # Equi7 SA, Z00..Z07, GeoPackage
    python gridgen.py --format shp --outdir ./out
    python gridgen.py --finer 2                     # + Z08 (5 m) and Z09 (2.5 m)
    python gridgen.py --clip-to-limit               # only tiles touching the polygon
    python gridgen.py --limit other_limit.gpkg --prefix XX
    python gridgen.py --bbox -74 -34 -28 6 --prefix BR
    python gridgen.py --tile-info SA0331123         # decode a tile code
"""
import argparse
import math
import os
from dataclasses import dataclass
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import shapely
from shapely.geometry import Polygon, box

# --------------------------------------------------------------------------
# BDC grid constants (the same as BDC_SM_V2 / BDC_MD_V2 / BDC_LG_V2)
# --------------------------------------------------------------------------
BDC_PROJ4 = ("+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 "
             "+x_0=5000000 +y_0=10000000 +ellps=GRS80 +units=m +no_defs")
BDC_CRS = pyproj.CRS.from_proj4(BDC_PROJ4)
BDC_EPSG = 10857
BDC_SHAPE = 10560  # pixels per tile (width = height)

# Upper-left corner (x_min_grid, y_max_grid) shared by the BDC_*_V2 grids.
# It is the value computed by cube_builder/grids.py for the Brazil bbox
# (LG tile "000002" starts at x=2624000, y_top=11953600-2*422400).
BDC_ORIGIN = (2624000.0, 11953600.0)

# name, resolution (m/pixel) — coarsest to finest
BDC_LEVELS = (("LG", 40.0), ("MD", 20.0), ("SM", 10.0))
LG_TILE = BDC_LEVELS[0][1] * BDC_SHAPE  # 422400 m

DEFAULT_LIMIT = Path(__file__).resolve().parent / "Limits" / "equi7_sa_zone.gpkg"
DEFAULT_PREFIX = "Q"

# Densification step (degrees) applied to the limit before projecting:
# straight lon/lat edges become curves in Albers, and the projected bbox must
# account for those curves.
DENSIFY_DEG = 0.1

# Maximum number of tiles built in memory at once when generating/writing a level.
CHUNK_TILES = 1_000_000

QUAD_DIRS = {"0": "NW", "1": "NE", "2": "SW", "3": "SE"}


# --------------------------------------------------------------------------
# Quadkey
# --------------------------------------------------------------------------
def quadkey(col, row, level):
    """(col, row) at `level` -> quadkey of `level` digits (0-3).
    row grows to the SOUTH (top to bottom), as in the BDC."""
    digits = []
    for i in range(level, 0, -1):
        mask = 1 << (i - 1)
        digits.append(str((1 if col & mask else 0) + (2 if row & mask else 0)))
    return "".join(digits)


def parse_quadkey(qk):
    """Inverse of quadkey(): returns (col, row, level)."""
    col = row = 0
    for c in qk:
        if c not in QUAD_DIRS:
            raise ValueError(f"Invalid quadkey digit: {c!r}")
        d = int(c)
        col = col * 2 + (d & 1)
        row = row * 2 + (d >> 1)
    return col, row, len(qk)


def split_code(code):
    """Split "SA0331123" into ("SA", "0331123")."""
    i = next((k for k in range(len(code) - 1, -1, -1) if code[k] not in QUAD_DIRS), -1) + 1
    return code[:i], code[i:]


# --------------------------------------------------------------------------
# Grid definition
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class QuadGrid:
    """Quadtree anchored on the BDC LG lattice.

    root_x, root_y: upper-left corner of the root tile (on an LG vertex)
    lg_depth: quadtree level that matches LG (root = LG x 2^lg_depth)
    """
    root_x: float
    root_y: float
    lg_depth: int
    prefix: str = DEFAULT_PREFIX
    finer: int = 0

    @classmethod
    def from_extent(cls, bounds, prefix=DEFAULT_PREFIX, finer=0):
        """Smallest root (LG x 2^k) aligned to the LG lattice that covers
        `bounds` (xmin, ymin, xmax, ymax, in metres in the BDC projection),
        centred on the required range of LG tiles."""
        xmin, ymin, xmax, ymax = bounds
        x0, y0 = BDC_ORIGIN
        h0 = math.floor((xmin - x0) / LG_TILE)
        h1 = math.ceil((xmax - x0) / LG_TILE)   # exclusive
        v0 = math.floor((y0 - ymax) / LG_TILE)
        v1 = math.ceil((y0 - ymin) / LG_TILE)   # exclusive
        nh, nv = h1 - h0, v1 - v0
        depth = (max(nh, nv, 1) - 1).bit_length()  # ceil(log2(n))
        n = 1 << depth
        root_h = h0 - (n - nh) // 2
        root_v = v0 - (n - nv) // 2
        return cls(x0 + root_h * LG_TILE, y0 - root_v * LG_TILE, depth, prefix, finer)

    # levels -------------------------------------------------------------
    @property
    def max_level(self):
        return self.lg_depth + len(BDC_LEVELS) - 1 + self.finer

    def bdc_alias(self, level):
        i = level - self.lg_depth
        return BDC_LEVELS[i][0] if 0 <= i < len(BDC_LEVELS) else None

    def level_name(self, level):
        alias = self.bdc_alias(level)
        return f"Z{level:02d}" + (f"_{alias}" if alias else "")

    def tile_size(self, level):
        return LG_TILE * 2.0 ** (self.lg_depth - level)

    def resolution(self, level):
        return BDC_LEVELS[0][1] * 2.0 ** (self.lg_depth - level)

    # tiles --------------------------------------------------------------
    def code(self, col, row, level):
        return self.prefix + quadkey(col, row, level)

    def decode(self, code):
        prefix, qk = split_code(code)
        if prefix != self.prefix:
            raise ValueError(f"Prefix {prefix!r} differs from the grid prefix ({self.prefix!r})")
        return parse_quadkey(qk)

    def tile_bounds(self, col, row, level):
        size = self.tile_size(level)
        x1 = self.root_x + col * size
        y1 = self.root_y - row * size
        return x1, y1 - size, x1 + size, y1

    def tile_polygon(self, col, row, level):
        x1, y2, x2, y1 = self.tile_bounds(col, row, level)
        return Polygon([(x1, y2), (x2, y2), (x2, y1), (x1, y1), (x1, y2)])

    def tile_range(self, level, bounds):
        """Inclusive (c0, c1, r0, r1) of the `level` tiles that intersect
        `bounds` (area only: tiles that merely touch an edge do not count)."""
        xmin, ymin, xmax, ymax = bounds
        size = self.tile_size(level)
        last = (1 << level) - 1
        c0 = max(0, math.floor((xmin - self.root_x) / size))
        c1 = min(last, math.ceil((xmax - self.root_x) / size) - 1)
        r0 = max(0, math.floor((self.root_y - ymax) / size))
        r1 = min(last, math.ceil((self.root_y - ymin) / size) - 1)
        return c0, c1, r0, r1

    def bdc_tile(self, col, row, level):
        """Official BDC name ("hhhvvv") of the tile on the LG/MD/SM levels.
        None if the level is not a BDC level or the indices fall outside the
        3-digit scheme (tiles west/north of the BDC_*_V2 origin)."""
        if self.bdc_alias(level) is None:
            return None
        size = self.tile_size(level)
        x1, _, _, y1 = self.tile_bounds(col, row, level)
        h = round((x1 - BDC_ORIGIN[0]) / size)
        v = round((BDC_ORIGIN[1] - y1) / size)
        if 0 <= h <= 999 and 0 <= v <= 999:
            return f"{h:03d}{v:03d}"
        return None

    def neighbors(self, col, row, level):
        last = (1 << level) - 1
        out = []
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dc == 0 and dr == 0:
                    continue
                c, r = col + dc, row + dr
                if 0 <= c <= last and 0 <= r <= last:
                    out.append(self.code(c, r, level))
        return out


# --------------------------------------------------------------------------
# Limit / extent
# --------------------------------------------------------------------------
def _to_bdc(geom, crs):
    geom = shapely.segmentize(geom, DENSIFY_DEG) if pyproj.CRS(crs).is_geographic else geom
    return gpd.GeoSeries([geom], crs=crs).to_crs(BDC_CRS).iloc[0]


def read_limit(path):
    """Read the limit vector -> (geometry in the BDC projection, suggested prefix)."""
    gdf = gpd.read_file(path)
    if gdf.crs is None:
        raise ValueError(f"{path} has no CRS defined")
    name = None
    if len(gdf) == 1 and "name" in gdf.columns and isinstance(gdf["name"].iloc[0], str):
        name = gdf["name"].iloc[0]
    return _to_bdc(gdf.geometry.union_all(), gdf.crs), name


def bbox_limit(w, s, e, n):
    """lon/lat (WGS84) bbox -> geometry in the BDC projection."""
    return _to_bdc(box(w, s, e, n), "EPSG:4326")


# --------------------------------------------------------------------------
# Generation
# --------------------------------------------------------------------------
def _quadkeys(cols, rows, level):
    """Vectorised quadkey() for col/row arrays."""
    out = np.full(cols.shape, "", dtype=f"<U{max(level, 1)}")
    for i in range(level, 0, -1):
        digit = ((cols >> (i - 1)) & 1) + 2 * ((rows >> (i - 1)) & 1)
        out = np.char.add(out, digit.astype("U1"))
    return out


def level_frame(grid, level, c0, c1, r0, r1):
    """GeoDataFrame with the `level` tiles in columns c0..c1 and rows
    r0..r1 (inclusive), in row-major order."""
    cols, rows = np.meshgrid(np.arange(c0, c1 + 1, dtype=np.int64),
                             np.arange(r0, r1 + 1, dtype=np.int64))
    cols, rows = cols.ravel(), rows.ravel()
    size = grid.tile_size(level)
    x1 = grid.root_x + cols * size
    y1 = grid.root_y - rows * size
    x2, y2 = x1 + size, y1 - size
    # same ring as tile_polygon(): (x1,y2) (x2,y2) (x2,y1) (x1,y1) (x1,y2)
    ring = np.stack([np.stack([x1, y2], -1), np.stack([x2, y2], -1),
                     np.stack([x2, y1], -1), np.stack([x1, y1], -1),
                     np.stack([x1, y2], -1)], axis=1)
    codes = np.char.add(grid.prefix, _quadkeys(cols, rows, level))
    data = {"tile": codes,
            "parent": np.char.add(grid.prefix, _quadkeys(cols >> 1, rows >> 1, level - 1))
                      if level else np.full(cols.shape, ""),
            "level": np.full(cols.shape, level, dtype=np.int32),
            "col": cols, "row": rows,
            "res_m": np.full(cols.shape, grid.resolution(level))}
    if grid.bdc_alias(level) is not None:
        data["bdc_tile"] = [grid.bdc_tile(c, r, level) for c, r in zip(cols, rows)]
    return gpd.GeoDataFrame(data, geometry=shapely.polygons(ring), crs=BDC_CRS)


def iter_level(grid, level, extent_bounds, clip_geom=None, chunk_tiles=CHUNK_TILES):
    """Yield the tiles of one level in bands of rows (each with up to
    ~chunk_tiles tiles), so that fine levels do not exhaust memory."""
    c0, c1, r0, r1 = grid.tile_range(level, extent_bounds)
    band = max(1, chunk_tiles // (c1 - c0 + 1))
    for rs in range(r0, r1 + 1, band):
        gdf = level_frame(grid, level, c0, c1, rs, min(r1, rs + band - 1))
        if clip_geom is not None:
            gdf = gdf[gdf.intersects(clip_geom)].reset_index(drop=True)
        yield gdf


def generate_grids(grid, extent_bounds, clip_geom=None):
    """Generate every level Z00..max_level in memory. Each level holds the
    tiles that intersect `extent_bounds` (bbox in the BDC projection) and,
    if given, `clip_geom`. Returns {level_name: GeoDataFrame}.
    For very fine levels use iter_level() + save_grid(append=True)."""
    if clip_geom is not None:
        shapely.prepare(clip_geom)
    return {grid.level_name(level): pd.concat(
                list(iter_level(grid, level, extent_bounds, clip_geom)), ignore_index=True)
            for level in range(grid.max_level + 1)}


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------
def tag_epsg_in_prj(shp_path, epsg):
    """Append AUTHORITY["EPSG","<epsg>"] to the .prj, as in the original BDC
    files (an internal label; it need not exist in the official registry)."""
    prj_path = os.path.splitext(shp_path)[0] + ".prj"
    if not os.path.exists(prj_path):
        return
    with open(prj_path) as f:
        wkt = f.read().strip()
    if wkt.endswith("]"):
        with open(prj_path, "w") as f:
            f.write(wkt[:-1] + f', AUTHORITY["EPSG","{epsg}"]]')


def save_grid(gdf, name, outdir, fmt, epsg, append=False):
    """Write one level; with append=True, append to the existing file."""
    os.makedirs(outdir, exist_ok=True)
    mode = "a" if append else "w"
    if fmt in ("shp", "both"):
        shp_path = os.path.join(outdir, f"{name}.shp")
        gdf.to_file(shp_path, driver="ESRI Shapefile", mode=mode)
        if not append:
            tag_epsg_in_prj(shp_path, epsg)
    if fmt in ("gpkg", "both"):
        gdf.to_file(os.path.join(outdir, f"{name}.gpkg"), driver="GPKG", layer=name,
                    mode=mode)


def print_tile_info(grid, code):
    col, row, level = grid.decode(code)
    if level > grid.max_level:
        raise ValueError(f"Level {level} is beyond the finest grid level ({grid.max_level})")
    xmin, ymin, xmax, ymax = grid.tile_bounds(col, row, level)
    print(f"tile:     {code}")
    print(f"level:    {grid.level_name(level)} ({grid.resolution(level):g} m, "
          f"{grid.tile_size(level):.0f} m tile)")
    print(f"col/row:  {col} {row}")
    print(f"bounds:   {xmin:.1f} {ymin:.1f} {xmax:.1f} {ymax:.1f}")
    bdc = grid.bdc_tile(col, row, level)
    if bdc:
        print(f"bdc_tile: BDC_{grid.bdc_alias(level)}_V2 {bdc}")
    if level:
        print(f"parent:   {code[:-1]}")
    if level < grid.max_level:
        print("children:", " ".join(code + d for d in QUAD_DIRS))
    print("neighbors:", " ".join(grid.neighbors(col, row, level)))


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Hierarchical quadtree grid in the BDC projection, with "
                    "levels identical to BDC_LG/MD/SM_V2.")
    ap.add_argument("--limit", default=str(DEFAULT_LIMIT),
                    help="Vector whose BBOX (projected to the BDC) sets the extent. "
                         "Default: Limits/equi7_sa_zone.gpkg (Equi7 SA).")
    ap.add_argument("--bbox", nargs=4, type=float, metavar=("W", "S", "E", "N"),
                    help="lon/lat bbox instead of --limit.")
    ap.add_argument("--prefix", default=None,
                    help="Tile code prefix. Default: the limit's 'name' field "
                         f"(e.g. 'SA'), else '{DEFAULT_PREFIX}'.")
    ap.add_argument("--finer", type=int, default=0,
                    help="Extra levels below SM (5 m, 2.5 m, ...). Default: 0.")
    ap.add_argument("--clip", default=None,
                    help="Vector: keep only the tiles that intersect it.")
    ap.add_argument("--clip-to-limit", action="store_true",
                    help="Use the --limit geometry itself as --clip.")
    ap.add_argument("--epsg", type=int, default=BDC_EPSG,
                    help="EPSG label written to the .prj. Default: 10857.")
    ap.add_argument("--format", choices=["shp", "gpkg", "both"], default="gpkg")
    ap.add_argument("--outdir", default="./output")
    ap.add_argument("--tile-info", default=None,
                    help="Generate nothing: decode a tile code (use the same "
                         "--limit/--bbox/--prefix as the generation).")
    args = ap.parse_args()

    if args.bbox:
        limit_geom, limit_name = bbox_limit(*args.bbox), None
    else:
        limit_geom, limit_name = read_limit(args.limit)
    prefix = args.prefix or limit_name or DEFAULT_PREFIX
    extent = limit_geom.bounds

    grid = QuadGrid.from_extent(extent, prefix=prefix, finer=args.finer)

    if args.tile_info:
        print_tile_info(grid, args.tile_info)
        return

    clip_geom = None
    if args.clip_to_limit:
        clip_geom = limit_geom
    elif args.clip:
        clip_geom = gpd.read_file(args.clip).to_crs(BDC_CRS).union_all()

    root = grid.tile_size(0)
    print(f"bbox BDC: {extent[0]:.1f} {extent[1]:.1f} {extent[2]:.1f} {extent[3]:.1f}")
    print(f"root {prefix}: x={grid.root_x:.0f} y_top={grid.root_y:.0f} "
          f"side={root:.0f} m ({1 << grid.lg_depth} x {1 << grid.lg_depth} LG tiles)")

    if clip_geom is not None:
        shapely.prepare(clip_geom)
    for level in range(grid.max_level + 1):
        name = f"{prefix}_{grid.level_name(level)}"
        total = 0
        for i, gdf in enumerate(iter_level(grid, level, extent, clip_geom)):
            save_grid(gdf, name, args.outdir, args.format, args.epsg, append=i > 0)
            total += len(gdf)
        print(f"{name}: {total} tiles ({grid.tile_size(level):g} m) "
              f"-> {args.outdir}/{name}.*", flush=True)


if __name__ == "__main__":
    main()
