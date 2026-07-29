# BDC Grid Generator

A single-file Python script that regenerates the Brazil Data Cube (BDC)
hierarchical grids (`SM`/`MD`/`LG`, or any custom hierarchy), reproducing the
exact math used by `cube_builder/grids.py`.

The script is invoked as `gridgen.py` and can also replicate example grids from
built-in presets such as `central_america` and `moz`.

- Albers Equal Area (or Sinusoidal) projection
- Same shared grid origin (`x_min_grid`/`y_max_grid`) across every level
- `tile_size = resolution (m/pixel) x shape (pixels)`

Validated against the real original `BDC_LG_V2`/`BDC_MD_V2`/`BDC_SM_V2`
shapefiles: every original tile is reproduced with identical coordinates.

## Features

- Regular and hierarchical grids, any number of levels
- Built-in region presets (Brazil, South America) or any custom bbox/projection
- Add coarser levels above the root (`--above`) or finer levels below it
  (extra `--level` entries)
- Parent-child tile relationships, compact hierarchical tile codes
- Tile lookup: containment / neighbors (`--tile-info`)
- Shapefile, GeoPackage, or both

---

## Installation

```bash
pip install geopandas shapely pyproj
```

---

## Basic usage

Regenerate the 3 official BDC grids (`G`=LG, `H`=MD, `I`=SM) for Brazil,
saved as GeoPackage in `./output`:

```bash
python3 gridgen.py
```

Shapefile instead (or both formats):

```bash
python3 gridgen.py --format shp
python3 gridgen.py --format both
```

Custom EPSG label and output folder:

```bash
python3 gridgen.py --epsg 100001 --outdir ./saida
```

Clip to a territory outline (so the result matches the official shapefiles
tile-for-tile at the border, instead of a rectangular bbox):

```bash
python3 gridgen.py --clip brasil.shp
```

---

## Region / area

Use a built-in preset:

```bash
python3 gridgen.py --region brasil          # default
python3 gridgen.py --region america_do_sul  # whole South America continent + nearby islands
```

`america_do_sul` deliberately reuses Brazil's exact meridian/standard
parallels and is anchored to Brazil's own origin — so every tile inside
Brazil comes out geometrically identical to the official `BDC_LG_V2`/`MD`/`SM`,
and the bigger region just adds tiles around it.

Or define your own area anywhere in the world:

```bash
python3 gridgen.py --bbox -10 35 40 70 --meridian 15 --lat0 50 --lat1 40 --lat2 60
```

`--bbox`/`--meridian`/`--lat0`/`--lat1`/`--lat2`, when given, always take
priority over `--region`.

---

## Levels: coarser (`--above`) and finer (`--level`)

The default hierarchy is `G` (40m, the old LG) → `H` (20m, MD) → `I` (10m, SM).
Levels use a single-letter naming scheme anchored at `G`: levels **coarser**
than G walk backwards through the alphabet (`F, E, D, C, B, A`), levels
**finer** than I walk forward (`J, K, L, ...`).

### Adding coarser levels above G (quadtree pyramid: 1, 4, 16, 64... tiles)

`--above N` inserts N levels above the first defined level automatically,
doubling the tile size (1/4 the tiles) at each step:

```bash
python3 gridgen.py --above 3
# generates: D (320m) -> E (160m) -> F (80m) -> G (40m) -> H -> I
```

The more `--above`, the closer the top level gets to "a single tile covering
the whole region" — and the shorter its tile codes get, since the root
code's digit width auto-adjusts to however many root tiles actually exist
(e.g. `--above 6` over South America leaves only 4 root tiles: codes `00`,
`01`, `10`, `11`).

### Adding finer levels below I

There's no `--below` flag (finer levels aren't a fixed doubling pyramid the
way coarser ones are), so you define the full hierarchy yourself with
`--level` — note it **replaces** the whole list, so repeat G/H/I too:

```bash
python3 gridgen.py --region america_do_sul \
  --level G:40 --level H:20 --level I:10 \
  --level J:5 --level K:2.5 --level L:1.25 --level M:0.625
```

Each level here just halves the previous resolution, continuing the
letter sequence naturally. The only rule: the ratio between consecutive
levels' resolutions must be a whole number (here always 2).

`--level` also works for completely custom hierarchies, independent of the
BDC letter scheme:

```bash
python3 gridgen.py --level MEU_LG:40 --level MEU_MD:20 --level MEU_SM:10
```

---

## Tile naming

The root level (the coarsest level actually being generated) gets a numeric
code `{ix}{iy}`, its digit width sized to fit however many root tiles exist
in this run (e.g. only 4 root tiles → 1 digit each → `00`, `01`, `10`, `11`).

Each finer level appends **one letter** (a-z) to its parent's code,
indicating which of the 4 sub-cells (2x2) it is in:

```
0001            <- root
0001a           <- child (1 letter added)
0001aa          <- grandchild (1 more letter)
```

This makes containment and neighbor lookups trivial from the string alone:

- **Containment**: `"0001aa".startswith("0001")` → it's inside tile `"0001"`
- **Neighbors**: decode `(ix, iy)` and compare against `ix±1, iy±1`
  (the `get_neighbors` function does this automatically)

Factors greater than 5 (rare — most levels use factor 2) don't fit in a
single letter (5x5=25 <= 26 letters) and fall back to the old fixed-width
numeric `dx+dy` suffix.

---

## Tile lookup

Decode a tile code — parent and neighbors — without generating anything:

```bash
python3 gridgen.py --tile-info 0001aa
```

---

## Recreating example grids from the originals folder

You can regenerate example grids from built-in presets without changing the
default Brazil workflow:

```bash
python3 gridgen.py --replicate bdc
python3 gridgen.py --replicate central_america
python3 gridgen.py --replicate moz
```

When `--replicate` is used, the script applies the built-in region parameters
for that preset and writes the outputs to `./output/<preset-name>` unless you
pass `--outdir` explicitly.

---

## Command-line reference

```
--level NAME:RES     name:resolution_in_meters, coarsest to finest. Repeatable.
                     Default: the 3 official BDC levels (G/H/I).
--above N            Insert N levels coarser than the first --level, doubling
                     the tile each step. Default: 0.
--region NAME        brasil (default) | america_do_sul
--bbox W S E N       Overrides --region's bbox.
--meridian DEG       Overrides --region's central meridian.
--lat0 / --lat1 / --lat2 DEG
                     Albers origin latitude / standard parallels (aea only).
                     Override --region's values.
--shape W H          Reference pixel shape. Default: 10560 10560.
--projection         aea (Albers, default) | sinu (Sinusoidal)
--epsg N             Projection label written into the .prj (doesn't need to
                     be a real registered EPSG). Default: 10857.
--format             shp | gpkg (default) | both
--outdir DIR         Output folder. Default: ./output
--clip PATH          Vector file (shp/gpkg/geojson) to clip the grids by.
--tile-info CODE     Decode a tile code (parent + neighbors) and exit.
--replicate NAME
                     Recreate an example grid from a built-in preset
                     (bdc, central_america, moz).
```

---

## Requirements

- Python ≥ 3.10
- GeoPandas
- Shapely
- PyProj

---

## License

MIT
