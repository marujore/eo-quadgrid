#!/usr/bin/env python3
"""
gridgen.py — Gerador de grade hierárquica (quadtree) compatível com a BDC.

O QUE ESTE SCRIPT FAZ
----------------------
Gera uma grade hierárquica do tipo quadtree na projeção da BDC (Albers Equal
Area do Brasil, rótulo EPSG 10857), cobrindo a área delimitada por um vetor
de limite — por padrão a zona South America (SA) do Equi7Grid
(Limits/equi7_sa_zone.gpkg). Só o BBOX do limite, já projetado na Albers da
BDC, é usado para definir a extensão; a grade pode passar desse bbox (os
tiles são sempre inteiros).

GARANTIA DE COMPATIBILIDADE COM A BDC
-------------------------------------
Três níveis da quadtree são geometricamente IDÊNTICOS às grades oficiais
BDC_LG_V2, BDC_MD_V2 e BDC_SM_V2 (mesmos vértices, mesma origem):

    LG = 40 m x 10560 px = 422400 m
    MD = 20 m x 10560 px = 211200 m
    SM = 10 m x 10560 px = 105600 m

Isso funciona porque o tile raiz da quadtree é ancorado num vértice da malha
LG oficial (origem BDC_ORIGIN) e tem lado LG x 2^k. Cada subdivisão por 2
cai então exatamente sobre a malha LG, e depois sobre MD e SM (LG/2, LG/4).

NÍVEIS
------
    Z00            1 tile raiz (lado LG x 2^k, k mínimo que cobre o bbox)
    Z01 .. Z(k-1)  níveis intermediários (cada um divide o anterior em 2x2)
    Z(k)_LG        idêntico à BDC_LG_V2
    Z(k+1)_MD      idêntico à BDC_MD_V2
    Z(k+2)_SM      idêntico à BDC_SM_V2
    Z(k+3)...      níveis mais finos opcionais (--finer N: 5 m, 2.5 m, ...)

Para o limite Equi7 SA, k = 5 (raiz de 32 x 32 tiles LG = 13516.8 km), logo
LG = Z05, MD = Z06, SM = Z07.

NOMENCLATURA DOS TILES (quadkey)
--------------------------------
Código = prefixo da zona + quadkey, 1 dígito (0-3) por nível abaixo da raiz:

    0 = NW   1 = NE
    2 = SW   3 = SE

    SA            <- raiz (Z00)
    SA2           <- Z01, quadrante sudoeste da raiz
    SA21303       <- Z05 (LG)
    SA2130312     <- Z07 (SM)

O comprimento do quadkey é o próprio nível; o pai é o código sem o último
dígito; contenção é prefixo ("SA2130312".startswith("SA21303")). Nos níveis
LG/MD/SM o atributo `bdc_tile` guarda também o nome oficial BDC ("hhhvvv")
quando o tile existe no esquema original (índices 0..999).

DEPENDÊNCIAS
------------
    pip install geopandas shapely pyproj

USO
---
    python gridgen.py                               # Equi7 SA, Z00..Z07, GeoPackage
    python gridgen.py --format shp --outdir ./saida
    python gridgen.py --finer 2                     # + Z08 (5 m) e Z09 (2.5 m)
    python gridgen.py --clip-to-limit               # só tiles que tocam o polígono
    python gridgen.py --limit outro_limite.gpkg --prefix XX
    python gridgen.py --bbox -74 -34 -28 6 --prefix BR
    python gridgen.py --tile-info SA2130312         # decodifica um tile
"""
import argparse
import math
import os
from dataclasses import dataclass
from pathlib import Path

import geopandas as gpd
import pyproj
import shapely
from shapely.geometry import Polygon, box

# --------------------------------------------------------------------------
# Constantes da grade BDC (as mesmas de BDC_SM_V2 / BDC_MD_V2 / BDC_LG_V2)
# --------------------------------------------------------------------------
BDC_PROJ4 = ("+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 "
             "+x_0=5000000 +y_0=10000000 +ellps=GRS80 +units=m +no_defs")
BDC_CRS = pyproj.CRS.from_proj4(BDC_PROJ4)
BDC_EPSG = 10857
BDC_SHAPE = 10560  # pixels por tile (largura = altura)

# Canto superior-esquerdo (x_min_grid, y_max_grid) compartilhado pelas grades
# BDC_*_V2. É o valor calculado por cube_builder/grids.py para o bbox do
# Brasil (tile LG "000002" começa em x=2624000, y_top=11953600-2*422400).
BDC_ORIGIN = (2624000.0, 11953600.0)

# nome, resolução (m/pixel) — do mais grosso para o mais fino
BDC_LEVELS = (("LG", 40.0), ("MD", 20.0), ("SM", 10.0))
LG_TILE = BDC_LEVELS[0][1] * BDC_SHAPE  # 422400 m

DEFAULT_LIMIT = Path(__file__).resolve().parent / "Limits" / "equi7_sa_zone.gpkg"
DEFAULT_PREFIX = "Q"

# Densificação (graus) do limite antes de projetar: lados retos em lon/lat
# viram curvas na Albers, e o bbox projetado precisa enxergar essas curvas.
DENSIFY_DEG = 0.1

QUAD_DIRS = {"0": "NW", "1": "NE", "2": "SW", "3": "SE"}


# --------------------------------------------------------------------------
# Quadkey
# --------------------------------------------------------------------------
def quadkey(col, row, level):
    """(col, row) no nível `level` -> quadkey de `level` dígitos (0-3).
    row cresce para o SUL (de cima para baixo), como na BDC."""
    digits = []
    for i in range(level, 0, -1):
        mask = 1 << (i - 1)
        digits.append(str((1 if col & mask else 0) + (2 if row & mask else 0)))
    return "".join(digits)


def parse_quadkey(qk):
    """Inverso de quadkey(): devolve (col, row, level)."""
    col = row = 0
    for c in qk:
        if c not in QUAD_DIRS:
            raise ValueError(f"Dígito de quadkey inválido: {c!r}")
        d = int(c)
        col = col * 2 + (d & 1)
        row = row * 2 + (d >> 1)
    return col, row, len(qk)


def split_code(code):
    """Separa "SA2130312" em ("SA", "2130312")."""
    i = next((k for k in range(len(code) - 1, -1, -1) if code[k] not in QUAD_DIRS), -1) + 1
    return code[:i], code[i:]


# --------------------------------------------------------------------------
# Definição da grade
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class QuadGrid:
    """Quadtree ancorada na malha LG da BDC.

    root_x, root_y: canto superior-esquerdo do tile raiz (em um vértice LG)
    lg_depth: nível da quadtree que coincide com a LG (raiz = LG x 2^lg_depth)
    """
    root_x: float
    root_y: float
    lg_depth: int
    prefix: str = DEFAULT_PREFIX
    finer: int = 0

    @classmethod
    def from_extent(cls, bounds, prefix=DEFAULT_PREFIX, finer=0):
        """Menor raiz (LG x 2^k) alinhada à malha LG que cobre `bounds`
        (xmin, ymin, xmax, ymax, em metros na projeção BDC), centrada no
        intervalo de tiles LG necessário."""
        xmin, ymin, xmax, ymax = bounds
        x0, y0 = BDC_ORIGIN
        h0 = math.floor((xmin - x0) / LG_TILE)
        h1 = math.ceil((xmax - x0) / LG_TILE)   # exclusivo
        v0 = math.floor((y0 - ymax) / LG_TILE)
        v1 = math.ceil((y0 - ymin) / LG_TILE)   # exclusivo
        nh, nv = h1 - h0, v1 - v0
        depth = (max(nh, nv, 1) - 1).bit_length()  # ceil(log2(n))
        n = 1 << depth
        root_h = h0 - (n - nh) // 2
        root_v = v0 - (n - nv) // 2
        return cls(x0 + root_h * LG_TILE, y0 - root_v * LG_TILE, depth, prefix, finer)

    # níveis -------------------------------------------------------------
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
            raise ValueError(f"Prefixo {prefix!r} diferente do da grade ({self.prefix!r})")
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
        """(c0, c1, r0, r1), inclusivos, dos tiles de `level` que intersectam
        `bounds` (só a área, bordas apenas encostando não contam)."""
        xmin, ymin, xmax, ymax = bounds
        size = self.tile_size(level)
        last = (1 << level) - 1
        c0 = max(0, math.floor((xmin - self.root_x) / size))
        c1 = min(last, math.ceil((xmax - self.root_x) / size) - 1)
        r0 = max(0, math.floor((self.root_y - ymax) / size))
        r1 = min(last, math.ceil((self.root_y - ymin) / size) - 1)
        return c0, c1, r0, r1

    def bdc_tile(self, col, row, level):
        """Nome oficial BDC ("hhhvvv") do tile, nos níveis LG/MD/SM. None se o
        nível não é BDC ou se os índices caem fora do esquema de 3 dígitos
        (tiles a oeste/norte da origem da BDC_*_V2)."""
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
# Limite / extensão
# --------------------------------------------------------------------------
def _to_bdc(geom, crs):
    geom = shapely.segmentize(geom, DENSIFY_DEG) if pyproj.CRS(crs).is_geographic else geom
    return gpd.GeoSeries([geom], crs=crs).to_crs(BDC_CRS).iloc[0]


def read_limit(path):
    """Lê o vetor de limite -> (geometria na projeção BDC, nome sugerido p/ prefixo)."""
    gdf = gpd.read_file(path)
    if gdf.crs is None:
        raise ValueError(f"{path} não tem CRS definido")
    name = None
    if len(gdf) == 1 and "name" in gdf.columns and isinstance(gdf["name"].iloc[0], str):
        name = gdf["name"].iloc[0]
    return _to_bdc(gdf.geometry.union_all(), gdf.crs), name


def bbox_limit(w, s, e, n):
    """bbox em lon/lat (WGS84) -> geometria na projeção BDC."""
    return _to_bdc(box(w, s, e, n), "EPSG:4326")


# --------------------------------------------------------------------------
# Geração
# --------------------------------------------------------------------------
def generate_grids(grid, extent_bounds, clip_geom=None):
    """Gera todos os níveis Z00..max_level. Cada nível contém os tiles que
    intersectam `extent_bounds` (bbox na projeção BDC) e, se informado,
    `clip_geom`. Devolve {nome_do_nivel: GeoDataFrame}."""
    results = {}
    for level in range(grid.max_level + 1):
        c0, c1, r0, r1 = grid.tile_range(level, extent_bounds)
        is_bdc = grid.bdc_alias(level) is not None
        rows = []
        for row in range(r0, r1 + 1):
            for col in range(c0, c1 + 1):
                code = grid.code(col, row, level)
                rec = {"tile": code, "parent": code[:-1] if level else "",
                       "level": level, "col": col, "row": row,
                       "res_m": grid.resolution(level)}
                if is_bdc:
                    rec["bdc_tile"] = grid.bdc_tile(col, row, level)
                rec["geometry"] = grid.tile_polygon(col, row, level)
                rows.append(rec)
        gdf = gpd.GeoDataFrame(rows, geometry="geometry", crs=BDC_CRS)
        if clip_geom is not None:
            gdf = gdf[gdf.intersects(clip_geom)].reset_index(drop=True)
        results[grid.level_name(level)] = gdf
    return results


# --------------------------------------------------------------------------
# Saída
# --------------------------------------------------------------------------
def tag_epsg_in_prj(shp_path, epsg):
    """Insere AUTHORITY["EPSG","<epsg>"] no .prj, como nos arquivos originais
    da BDC (rótulo interno, não precisa existir no registro oficial)."""
    prj_path = os.path.splitext(shp_path)[0] + ".prj"
    if not os.path.exists(prj_path):
        return
    with open(prj_path) as f:
        wkt = f.read().strip()
    if wkt.endswith("]"):
        with open(prj_path, "w") as f:
            f.write(wkt[:-1] + f', AUTHORITY["EPSG","{epsg}"]]')


def save_grid(gdf, name, outdir, fmt, epsg):
    os.makedirs(outdir, exist_ok=True)
    if fmt in ("shp", "both"):
        shp_path = os.path.join(outdir, f"{name}.shp")
        gdf.to_file(shp_path, driver="ESRI Shapefile")
        tag_epsg_in_prj(shp_path, epsg)
    if fmt in ("gpkg", "both"):
        gdf.to_file(os.path.join(outdir, f"{name}.gpkg"), driver="GPKG", layer=name)


def print_tile_info(grid, code):
    col, row, level = grid.decode(code)
    if level > grid.max_level:
        raise ValueError(f"Nível {level} além do nível mais fino da grade ({grid.max_level})")
    xmin, ymin, xmax, ymax = grid.tile_bounds(col, row, level)
    print(f"tile:     {code}")
    print(f"nível:    {grid.level_name(level)} ({grid.resolution(level):g} m, "
          f"tile de {grid.tile_size(level):.0f} m)")
    print(f"col/row:  {col} {row}")
    print(f"bounds:   {xmin:.1f} {ymin:.1f} {xmax:.1f} {ymax:.1f}")
    bdc = grid.bdc_tile(col, row, level)
    if bdc:
        print(f"bdc_tile: BDC_{grid.bdc_alias(level)}_V2 {bdc}")
    if level:
        print(f"pai:      {code[:-1]}")
    if level < grid.max_level:
        print("filhos:  ", " ".join(code + d for d in QUAD_DIRS))
    print("vizinhos:", " ".join(grid.neighbors(col, row, level)))


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Grade hierárquica quadtree na projeção BDC, com níveis "
                    "idênticos a BDC_LG/MD/SM_V2.")
    ap.add_argument("--limit", default=str(DEFAULT_LIMIT),
                    help="Vetor cujo BBOX (projetado na BDC) define a extensão. "
                         "Padrão: Limits/equi7_sa_zone.gpkg (Equi7 SA).")
    ap.add_argument("--bbox", nargs=4, type=float, metavar=("W", "S", "E", "N"),
                    help="bbox em lon/lat no lugar de --limit.")
    ap.add_argument("--prefix", default=None,
                    help="Prefixo dos códigos de tile. Padrão: campo 'name' do "
                         f"limite (ex.: 'SA'), senão '{DEFAULT_PREFIX}'.")
    ap.add_argument("--finer", type=int, default=0,
                    help="Níveis extras abaixo da SM (5 m, 2.5 m, ...). Padrão: 0.")
    ap.add_argument("--clip", default=None,
                    help="Vetor para manter só os tiles que o intersectam.")
    ap.add_argument("--clip-to-limit", action="store_true",
                    help="Usa a própria geometria do --limit como --clip.")
    ap.add_argument("--epsg", type=int, default=BDC_EPSG,
                    help="Rótulo EPSG gravado no .prj. Padrão: 10857.")
    ap.add_argument("--format", choices=["shp", "gpkg", "both"], default="gpkg")
    ap.add_argument("--outdir", default="./output")
    ap.add_argument("--tile-info", default=None,
                    help="Não gera nada: decodifica um código de tile (mesma "
                         "--limit/--bbox/--prefix da geração).")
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
    print(f"raiz {prefix}: x={grid.root_x:.0f} y_top={grid.root_y:.0f} "
          f"lado={root:.0f} m ({1 << grid.lg_depth} x {1 << grid.lg_depth} tiles LG)")

    for level_name, gdf in generate_grids(grid, extent, clip_geom).items():
        name = f"{prefix}_{level_name}"
        save_grid(gdf, name, args.outdir, args.format, args.epsg)
        print(f"{name}: {len(gdf)} tiles -> {args.outdir}/{name}.*")


if __name__ == "__main__":
    main()
