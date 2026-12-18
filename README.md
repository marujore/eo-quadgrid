# eo-quadgrid — hierarchical quadtree grid for Earth observation

*Formerly `GridGen`; links to `github.com/marujore/GridGen` redirect here.*

A single-file Python script (`gridgen.py`) that generates a **quadtree grid**
in the Brazil Data Cube projection (Albers Equal Area, label `EPSG:10857`),
covering the bounding box of an area limit — by default the Equi7Grid South
America zone (`Limits/equi7_sa_zone.gpkg`).

Three levels of the quadtree are **geometrically identical** to the official
`BDC_LG_V2`, `BDC_MD_V2` and `BDC_SM_V2` grids (same vertices, same origin).
The tests check every original tile.

## Publication

This repository accompanies the paper:

> **A MULTI-RESOLUTION HIERARCHICAL SPATIAL GRID FOR EARTH OBSERVATION IMAGES
> IN SOUTH AMERICA**
> Rennan de Freitas Bezerra Marujo, Raphael Willian da Costa, Jeferson de Souza
> Arcanjo, Julio Cesar Lima D'Alge, Laércio Massaru Namikawa, Édipo Henrique
> Cremon, Gilberto Ribeiro de Queiroz and Karine Reis Ferreira.
> XXII Simpósio Brasileiro de Sensoriamento Remoto (SBSR), Fortaleza, CE,
> Brazil, April 25–28, 2027.

**Status:** accepted for presentation. It has not been published yet: it will
appear in the SBSR 2027 proceedings (*Anais do XXII SBSR*). The full reference
and link will be added here once they are available.

If you use eo-quadgrid before then, please cite it as:

```bibtex
@inproceedings{marujo2027sbsr,
  title     = {A Multi-Resolution Hierarchical Spatial Grid for Earth Observation Images in South America},
  author    = {Marujo, Rennan de Freitas Bezerra and Costa, Raphael Willian da and
               Arcanjo, Jeferson de Souza and D'Alge, Julio Cesar Lima and
               Namikawa, La{\'e}rcio Massaru and Cremon, {\'E}dipo Henrique and
               Queiroz, Gilberto Ribeiro de and Ferreira, Karine Reis},
  booktitle = {Anais do XXII Simp{\'o}sio Brasileiro de Sensoriamento Remoto (SBSR)},
  address   = {Fortaleza, CE, Brazil},
  year      = {2027},
  note      = {Accepted; to appear}
}
```

## How it works

1. The limit polygon is reprojected to BDC Albers. Only its **bbox** sets the
   extent.
2. The script picks the smallest root tile with side `LG × 2^k` that covers
   that bbox and **starts on a vertex of the official LG grid**
   (origin `x=2624000, y=11953600`).
3. Each level splits the previous one 2×2. Because the root sits on the LG
   grid, level `k` lands exactly on LG, `k+1` on MD and `k+2` on SM.

Tiles are always whole, so the grid can extend past the limit's bbox.

For the Equi7 SA zone, `k = 5` (root = 32 × 32 LG tiles = 13,516.8 km):

| Level    | Resolution | Tile size  | Equals       |
|----------|-----------:|-----------:|--------------|
| `Z00`    | 1280 m     | 13516.8 km | root (1 tile)|
| `Z01`    | 640 m      | 6758.4 km  |              |
| `Z02`    | 320 m      | 3379.2 km  |              |
| `Z03`    | 160 m      | 1689.6 km  |              |
| `Z04`    | 80 m       | 844.8 km   |              |
| `Z05_LG` | 40 m       | 422.4 km   | `BDC_LG_V2`  |
| `Z06_MD` | 20 m       | 211.2 km   | `BDC_MD_V2`  |
| `Z07_SM` | 10 m       | 105.6 km   | `BDC_SM_V2`  |
| `Z08`... | 5 m, ...   |            | `--finer N`  |

(Resolution assumes a 10560 × 10560 px tile, as in BDC.)

## Tile naming (quadkey)

`code = zone prefix + quadkey`, one digit per level below the root:

```
0 = NW  1 = NE
2 = SW  3 = SE

SA          root (Z00)
SA2         Z01, south-west quadrant
SA03311     Z05 (LG)  — same tile as BDC_LG_V2 "000002"
SA0331123   Z07 (SM)
```

- **Level**: the quadkey length.
- **Parent**: the code minus its last digit.
- **Containment**: prefix match (`"SA0331123".startswith("SA03311")`).
- **`bdc_tile` attribute**: on LG/MD/SM layers, the official BDC name
  (`hhhvvv`) when the tile exists in the original scheme. It is empty for
  tiles west or north of the BDC origin.

Attributes: `tile`, `parent`, `level`, `col`, `row`, `res_m`
(+ `bdc_tile` on LG/MD/SM).

### Example: one BDC_SM tile and its children

![BDC_SM tile 024022 (SA1232320) and its four Z08 children](docs/img/sm_024022_subdivision.png)

**(a)** Level `Z07`, which coincides with `BDC_SM_V2` (105.6 km tiles, 10 m
pixels). Each cell shows both names of the same tile: the official BDC name
(`hhhvvv`, top) and the eo-quadgrid quadkey (bottom). The highlighted tile is
`BDC_SM 024022`, i.e. `SA1232320`, whose `Z06` (`BDC_MD`) parent is
`SA123232`. Only three of its eight neighbours (`SA1232321`, `SA1232322`,
`SA1232323`) share that parent; the others belong to `SA123221`, `SA123223`
and `SA123230`. Adjacent tiles therefore do not always share a long prefix,
but a shared prefix always means containment in the same parent tile.

**(b)** The same tile split into level `Z08` (52.8 km tiles, 5 m pixels,
generated with `--finer 1`). The children are named by appending one digit to
the parent code, following the order `0 = NW`, `1 = NE`, `2 = SW`, `3 = SE`.
Every level below `SM` is built the same way, so finer levels stay nested in
the official BDC tiles and remain addressable by prefix.

Coordinates are in the BDC Albers projection (EPSG:10857 label), in km. The
figure is made by [`figures/plot_sm_subdivision.py`](figures/plot_sm_subdivision.py)
(`python figures/plot_sm_subdivision.py`, requires `matplotlib`); the script
writes PNG and PDF into `figures/`, and the copy shown here is kept in
`docs/img/`.

## Usage

```bash
pip install geopandas shapely pyproj

python gridgen.py                               # Equi7 SA, Z00..Z07, GeoPackage in ./output
python gridgen.py --format shp --outdir ./out   # shapefile (.prj tagged EPSG 10857)
python gridgen.py --finer 2                     # adds Z08 (5 m) and Z09 (2.5 m)
python gridgen.py --clip-to-limit               # keep only tiles touching the Equi7 polygon
python gridgen.py --limit other.gpkg --prefix XX
python gridgen.py --bbox -74 -34 -28 6 --prefix BR
python gridgen.py --tile-info SA03311           # bounds, parent, children, neighbors, bdc_tile
```

Output files: `{prefix}_{level}.gpkg|shp`, e.g. `SA_Z05_LG.gpkg`.

The root position depends on the limit's bbox, so `--tile-info` needs the same
`--limit`/`--bbox`/`--prefix` that was used for generation.

## Command-line reference

```
--limit PATH       Vector whose bbox (in BDC Albers) sets the extent.
                   Default: Limits/equi7_sa_zone.gpkg
--bbox W S E N     Lon/lat bbox instead of --limit.
--prefix STR       Tile code prefix. Default: the limit's 'name' field (SA), else Q.
--finer N          Extra levels below SM. Default: 0.
--clip PATH        Keep only tiles intersecting this vector.
--clip-to-limit    Use the --limit polygon itself as --clip.
--epsg N           EPSG label written to the .prj. Default: 10857.
--format           shp | gpkg (default) | both
--outdir DIR       Default: ./output
--tile-info CODE   Decode a tile code and exit.
```

## Tests

```bash
python -m pytest tests/
```

The tests that compare the `LG`/`MD`/`SM` levels with the official
`BDC_LG_V2`, `BDC_MD_V2` and `BDC_SM_V2` shapefiles need those files in
`originais/BDC/BDC_{LG,MD,SM}_V2/`. That folder is not versioned: when it is
missing, these tests are skipped and the others still run.

## Equi7Grid attribution

The default limit, [`Limits/equi7_sa_zone.gpkg`](Limits/), is the South America
zone of the [Equi7Grid](https://github.com/TUW-GEO/Equi7Grid) (© TU Wien),
licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The
geometry was extracted unchanged and saved as a GeoPackage; see
[`Limits/README.md`](Limits/README.md) for details.

> Bauer-Marschallinger, B., Sabel, D., & Wagner, W. (2014). Optimisation of
> global grids for high-resolution remote sensing data. *Computers &
> Geosciences*, 72, 84–93. https://doi.org/10.1016/j.cageo.2014.07.005

## License

eo-quadgrid is released under the GNU GPL v3; see [`LICENSE`](LICENSE). The file
`Limits/equi7_sa_zone.gpkg` keeps its original CC BY 4.0 license.
