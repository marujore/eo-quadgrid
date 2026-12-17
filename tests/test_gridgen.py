import glob
import sys
from pathlib import Path

import pyogrio
import pytest
import shapely

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import gridgen  # noqa: E402

ORIGINALS = ROOT / "originais" / "BDC"


@pytest.fixture(scope="module")
def equi7():
    geom, name = gridgen.read_limit(gridgen.DEFAULT_LIMIT)
    grid = gridgen.QuadGrid.from_extent(geom.bounds, prefix=name)
    return grid, geom.bounds, gridgen.generate_grids(grid, geom.bounds)


def _read_original(level):
    # The original .prj cites EPSG:200000, unknown to PROJ: read without CRS.
    paths = glob.glob(str(ORIGINALS / f"BDC_{level}_V2" / "*.shp"))
    if not paths:
        pytest.skip(f"original BDC_{level}_V2 shapefile not found in {ORIGINALS}")
    path = paths[0]
    _, _, geoms, fields = pyogrio.raw.read(path)
    return [(t, shapely.from_wkb(g).bounds) for t, g in zip(fields[0], geoms)]


def test_quadkey_roundtrip():
    for level in range(0, 9):
        for col, row in [(0, 0), ((1 << level) - 1, 0), (3 % (1 << level), (1 << level) - 1)]:
            qk = gridgen.quadkey(col, row, level)
            assert len(qk) == level
            assert gridgen.parse_quadkey(qk) == (col, row, level)


def test_root_covers_extent(equi7):
    grid, (xmin, ymin, xmax, ymax), grids = equi7
    rx0, ry0, rx1, ry1 = grid.tile_bounds(0, 0, 0)
    assert rx0 <= xmin and ry0 <= ymin and rx1 >= xmax and ry1 >= ymax
    assert grid.prefix == "SA"
    assert len(grids["Z00"]) == 1


@pytest.mark.parametrize("alias", ["LG", "MD", "SM"])
def test_bdc_levels_identical(equi7, alias):
    grid, _, grids = equi7
    name = next(n for n in grids if n.endswith(alias))
    gdf = grids[name]
    generated = {t: g.bounds for t, g in zip(gdf["bdc_tile"], gdf.geometry) if t}
    for tile, bounds in _read_original(alias):
        assert tile in generated, f"{alias} {tile} missing"
        assert generated[tile] == pytest.approx(bounds, abs=1e-6)


def test_children_nest_in_parent(equi7):
    grid, _, grids = equi7
    names = list(grids)
    for parent_name, child_name in zip(names[:-1], names[1:]):
        parents = dict(zip(grids[parent_name]["tile"], grids[parent_name].geometry))
        for code, parent, geom in zip(grids[child_name]["tile"],
                                      grids[child_name]["parent"],
                                      grids[child_name].geometry):
            assert parent == code[:-1]
            assert parents[parent].covers(geom)
