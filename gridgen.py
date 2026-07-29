#!/usr/bin/env python3
"""
gridgen.py — Gerador simples de grades hierárquicas no estilo Brazil Data Cube (BDC).

O QUE ESTE SCRIPT FAZ
----------------------
Regera as grades BDC_SM_V2, BDC_MD_V2 e BDC_LG_V2 (ou qualquer outra combinação
hierárquica que você definir), reproduzindo exatamente a matemática usada pelo
cube-builder (arquivo cube_builder/grids.py):

    - projeção Albers Equal Area (ou Sinusoidal)
    - mesma origem de grade (x_min_grid / y_max_grid) para todos os níveis
    - tile_size = resolução (m/pixel) x shape (pixels)

NOMENCLATURA HIERÁRQUICA (a parte nova pedida)
-----------------------------------------------
Os NÍVEIS (datasets/arquivos) usam letra única, com "G" como âncora (a
antiga LG): H=MD, I=SM, e assim por diante para níveis mais finos que você
definir manualmente com --level. Níveis mais GROSSOS que G (--above) usam
letras anteriores: F, E, D, C, B, A (veja a seção --above abaixo).

Já o CÓDIGO de cada tile individual é outra coisa: o nível mais "grosso"
sendo gerado (o nível raiz desta execução, seja G ou o topo de um --above)
recebe um código numérico "{ix}{iy}" com a largura mínima que caiba todos
os tiles raiz gerados (ex.: só 4 tiles raiz -> 1 dígito cada -> "00", "01",
"10", "11"; centenas de tiles raiz -> 2+ dígitos cada).

Cada nível mais fino apenas ACRESCENTA 1 letra (a-z) ao código do pai,
indicando em qual das 4 sub-células (2x2) ele está:

    parent_code + "letra"                   -> ex: "0111b"

A letra codifica o par (dx, dy) ∈ {0, 1} de qual sub-célula é (dx + dy*fator,
indexado no alfabeto a-z). Isso quer dizer que, só de olhar a string, você
já sabe:

    - CONTENÇÃO: "0111b".startswith("0111")  -> está dentro do tile "0111"
    - VIZINHANÇA: basta decodificar (ix, iy) e comparar com ix±1, iy±1
      (função get_neighbors faz isso automaticamente)

O código cresce só 1 caractere por nível abaixo do raiz, mesmo empilhando
muitos níveis com --above.

Fatores (filhos por eixo) maiores que 5 (raro; a maioria dos casos usa
fator 2) não cabem em 1 letra só (5x5=25 <= 26 letras do alfabeto) e caem de
volta no esquema numérico "dx+dy" de largura fixa.

NÍVEIS MAIS GROSSOS QUE A G (pirâmide tipo quadtree: 1, 4, 16, 64... tiles)
----------------------------------------------------------------------------
Use --above N para inserir automaticamente N níveis acima do primeiro nível
que você definiu, dobrando o tamanho do tile a cada passo (1/4 dos tiles a
cada nível acima). Ex.: com a G (40) como base e --above 3, o script cria
D (320) -> E (160) -> F (80) -> G (40) -> H -> I. Quanto mais --above, mais
perto de "1 único tile cobrindo toda a região" fica o topo (e mais curto
fica o código do nível raiz, já que a largura numérica se ajusta ao número
de tiles raiz).

REGIÃO / LOCALIDADE (Brasil, América do Sul, ou qualquer outro lugar)
----------------------------------------------------------------------
Use --region {brasil, america_do_sul} para usar um bbox/meridiano/paralelos
padrões e prontos, ou defina os seus com --bbox / --meridian / --lat0
--lat1 --lat2 (só usados na projeção "aea") para gerar a grade em qualquer
país ou continente. --bbox, se informado, sempre tem prioridade sobre
--region.

DEPENDÊNCIAS
------------
    pip install geopandas shapely pyproj

USO BÁSICO (regera as 3 grades originais, salvando em GeoPackage)
--------------------------------------------------------------
    python gridgen.py

Salvando como shapefile (ou nos dois formatos):
    python gridgen.py --format shp
    python gridgen.py --format both

Usando outro EPSG (rótulo da projeção customizada) e outra pasta de saída:
    python gridgen.py --epsg 100001 --outdir ./saida

Definindo seus próprios níveis (nome:resolução_em_metros), do mais grosso
para o mais fino:
    python gridgen.py --level MEU_LG:40 --level MEU_MD:20 --level MEU_SM:10

Adicionando 3 níveis mais grossos que a LG (pirâmide para cima):
    python gridgen.py --above 3

Gerando para a América do Sul em vez do Brasil:
    python gridgen.py --region america_do_sul

Gerando em qualquer outra localidade do mundo (bbox West,South,East,North
em graus, e o meridiano central da projeção):
    python gridgen.py --bbox -10 35 40 70 --meridian 15 --lat0 50 --lat1 40 --lat2 60

Recortando pelo território (opcional, para bater 100% com os shapefiles
originais, que foram recortados pelo contorno do Brasil):
    python gridgen.py --clip brasil.shp

Replicando uma grade exemplo a partir de um preset interno ou de um shapefile:
    python gridgen.py --replicate central_america
    python gridgen.py --replicate moz
    python gridgen.py --replicate ./originais/central_america/Central_America_LG.shp

Consultando um tile (contenção / vizinhos):
    python gridgen.py --tile-info 00011101
"""
import argparse
import math
import os
from pathlib import Path

import geopandas as gpd
import pyproj
from shapely.geometry import Polygon

# --------------------------------------------------------------------------
# Parâmetros padrão = os mesmos usados para gerar BDC_SM_V2 / BDC_MD_V2 / BDC_LG_V2
# --------------------------------------------------------------------------
DEFAULT_PROJECTION = "aea"          # "aea" (Albers) ou "sinu" (Sinusoidal)
DEFAULT_SHAPE = (10560, 10560)      # pixels de referência (largura, altura)
DEFAULT_EPSG = 10857
# nome:resolução(m/pixel), do mais GROSSO (raiz) para o mais FINO.
# Nomenclatura em letra única, com "G" (a antiga LG) como âncora: níveis
# mais GROSSOS que G usam letras anteriores (F, E, D, ... — ver
# add_levels_above/--above) e níveis mais FINOS usam letras seguintes
# (H=MD, I=SM, J, K, ... se você definir mais níveis finos manualmente
# com --level).
DEFAULT_LEVELS = [("G", 40), ("H", 20), ("I", 10)]

# Resolução (m/pixel) usada SÓ para ancorar a origem da grade (compute_grid_origin
# usa isso para achar o "tile de referência" centrado no ponto (meridiano, lat0)
# e daí descontar meio tile). É a resolução da antiga BDC_SM_V2 (I), a mesma
# usada quando a grade oficial original foi gerada — por isso é uma constante
# FIXA, e não "a resolução do nível mais fino que eu pedi agora": se ela
# seguisse os --level do usuário, pedir um nível mais fino que I (J, K, ...)
# mudaria esse deslocamento de meio tile e desalinharia TODOS os níveis,
# inclusive G, em relação à grade oficial (foi exatamente esse bug que
# aconteceu ao gerar G..M — G saiu deslocado por causa do M).
ORIGIN_REF_RES = 10.0

SRC_CRS = "+proj=longlat +ellps=GRS80 +no_defs"

# Presets de região: bbox (w, s, e, n em graus) + parâmetros da Albers
# (meridiano central e paralelos padrão -1 e -2). --bbox / --meridian / --lat0
# / --lat1 / --lat2 sempre podem ser informados manualmente para gerar a
# grade em qualquer outro país ou continente.
#
# "america_do_sul" usa DE PROPÓSITO o mesmo meridiano/lat0/lat1/lat2 do
# "brasil": meridiano/paralelos diferentes mudam a projeção inteira (outra
# origem, outros eixos), então as células deixam de coincidir com as da
# BDC_LG_V2 original. Mantendo os mesmos parâmetros, só o bbox cresce e a
# grade da América do Sul é uma extensão exata da grade do Brasil (mesmas
# células, mesma origem compartilhada), não uma grade nova.
REGIONS = {
    "brasil": dict(
        bbox=(-73.98318215899995, -33.75117799399993,
              -28.847770352999916, 5.269580833000035),
        meridian=-54.0, lat0=-12.0, lat1=-2.0, lat2=-22.0,
    ),
    "america_do_sul": dict(
        # Continente inteiro + ilhas próximas: Galápagos/Equador (~-91.6W)
        # a oeste, Diego Ramírez/extremo sul do Chile (~-56.5S) ao sul,
        # arquipélago de São Pedro e São Paulo (~-29.3W) a leste, com
        # margem extra em cada direção.
        bbox=(-92.0, -58.0, -25.0, 14.0),
        meridian=-54.0, lat0=-12.0, lat1=-2.0, lat2=-22.0,
        # ancora a origem da grade no bbox do Brasil (não no próprio bbox,
        # maior) para que os vértices de TODOS os níveis, inclusive o raiz
        # (LG), coincidam exatamente com os da BDC_LG_V2/MD/SM originais.
        # Veja compute_grid_origin() para o porquê disso ser necessário.
        origin_region="brasil",
    ),
}
DEFAULT_REGION = "brasil"

REPLICATE_PRESETS = {
    "bdc": {
        "name": "bdc",
        "bbox": (-73.98318215899995, -33.75117799399993,
                 -28.847770352999916, 5.269580833000035),
        "meridian": -54.0,
        "lat0": -12.0,
        "lat1": -2.0,
        "lat2": -22.0,
        "levels": [("BDC_LG", 40), ("BDC_MD", 20), ("BDC_SM", 10)],
    },
    "central_america": {
        "name": "central_america",
        "bbox": (-95.0, 5.0, -75.0, 25.0),
        "meridian": -85.0,
        "lat0": 12.0,
        "lat1": 2.0,
        "lat2": 22.0,
    },
    "moz": {
        "name": "moz",
        "bbox": (30.0, -27.0, 42.0, -10.0),
        "meridian": 35.0,
        "lat0": -18.0,
        "lat1": -10.0,
        "lat2": -26.0,
    },
}

# Constantes derivadas da região padrão (Brasil), usadas como default quando
# generate_grids() é chamado diretamente (fora da CLI) ou quando nenhuma
# --region/--bbox/--meridian/--lat0/--lat1/--lat2 é informada.
DEFAULT_BBOX = REGIONS[DEFAULT_REGION]["bbox"]
DEFAULT_MERIDIAN = REGIONS[DEFAULT_REGION]["meridian"]
DEFAULT_LAT0 = REGIONS[DEFAULT_REGION]["lat0"]
DEFAULT_LAT1 = REGIONS[DEFAULT_REGION]["lat1"]
DEFAULT_LAT2 = REGIONS[DEFAULT_REGION]["lat2"]


# --------------------------------------------------------------------------
# Projeção
# --------------------------------------------------------------------------
def build_proj4(projection: str, meridian: float, lat0: float = -12.0,
                 lat1: float = -2.0, lat2: float = -22.0) -> str:
    """Monta a string proj4 da grade (Albers ou Sinusoidal), centrada no meridiano.
    lat0/lat1/lat2 (latitude de origem e paralelos padrão) só valem para 'aea' e
    devem ser ajustados para a região de interesse (os padrões são os do Brasil)."""
    if projection == "aea":
        return (f"+proj=aea +lat_0={lat0} +lon_0={meridian} +lat_1={lat1} +lat_2={lat2} "
                 f"+x_0=5000000 +y_0=10000000 +ellps=GRS80 +units=m +no_defs")
    if projection == "sinu":
        return (f"+proj=sinu +lon_0={meridian} +x_0=0 +y_0=0 "
                 f"+a=6371007.181 +b=6371007.181 +units=m +no_defs")
    raise ValueError("projection deve ser 'aea' ou 'sinu'")


def tag_epsg_in_prj(shp_path: str, epsg: int):
    """Insere um AUTHORITY["EPSG","<epsg>"] customizado no .prj gerado, do mesmo
    jeito que os arquivos originais da BDC trazem (rótulo/identificador interno,
    não precisa existir de fato no registro oficial do EPSG)."""
    prj_path = os.path.splitext(shp_path)[0] + ".prj"
    if not os.path.exists(prj_path):
        return
    with open(prj_path, "r") as f:
        wkt = f.read().strip()
    if wkt.endswith("]"):
        wkt = wkt[:-1] + f', AUTHORITY["EPSG","{epsg}"]]'
        with open(prj_path, "w") as f:
            f.write(wkt)


# --------------------------------------------------------------------------
# Cálculo da origem comum da grade (compartilhada por todos os níveis)
# --------------------------------------------------------------------------
def compute_grid_origin(bbox, meridian, ref_tile_size, transformer, lat0=-12.0,
                         origin_bbox=None):
    """Reproduz fielmente a lógica de cube_builder/grids.py::create_grids
    para achar (x_min_grid, y_max_grid) — o mesmo ponto de origem usado por
    TODOS os níveis da hierarquia.

    origin_bbox: bbox usado só para ANCORAR a origem (x_min_grid/y_max_grid).
    Por padrão é o próprio `bbox`. Ao expandir uma região que precisa
    reproduzir EXATAMENTE os vértices de uma grade já existente (ex.: a
    grade da América do Sul precisa coincidir com a BDC_LG_V2 do Brasil),
    passe aqui o bbox ORIGINAL (Brasil) — `bbox` continua controlando só a
    extensão de tiles a varrer. Sem isso, o ceil() usado para achar
    total_tiles_left/upper (calculado na resolução do nível mais FINO)
    depende do canto do bbox, e dois bboxes diferentes podem arredondar
    para uma origem que não é múltipla exata do tile do nível mais GROSSO
    entre si — daí os vértices do nível raiz (ex. LG) saírem deslocados de
    uma grade pra outra mesmo usando a mesma projeção."""
    if origin_bbox is None:
        origin_bbox = bbox
    w, s, e, n = bbox
    ow, os_, oe, on = origin_bbox
    tile_size_x, tile_size_y = ref_tile_size

    # ponto central (meridiano, lat0) -> sempre cai em (false_easting, false_northing).
    # lat0 tem que ser o MESMO lat_0 usado em build_proj4(), senão a origem da
    # grade fica ancorada numa latitude que não é o centro real da projeção.
    mx, my = transformer.transform([meridian], [lat0])
    mx, my = mx[0], my[0]

    xmin_center_tile = mx - tile_size_x / 2.0
    ymax_center_tile = my + tile_size_y / 2.0

    # envelope do origin_bbox (4 cantos) projetado na grade -> define a âncora
    corners_lon = [ow, oe, oe, ow]
    corners_lat = [os_, os_, on, on]
    xs, ys = transformer.transform(corners_lon, corners_lat)
    env_xmin = min(xs)
    env_ymax = max(ys)

    total_tiles_left = math.ceil(abs(xmin_center_tile - env_xmin) / tile_size_x)
    total_tiles_upper = math.ceil(abs(ymax_center_tile - env_ymax) / tile_size_y) + 1

    x_min_grid = xmin_center_tile - total_tiles_left * tile_size_x
    y_max_grid = ymax_center_tile + total_tiles_upper * tile_size_y

    # limites (linha central) usados para varrer as colunas/linhas de tiles
    # do bbox REAL sendo gerado (não do origin_bbox)
    xl, _ = transformer.transform([w], [0])
    xr, _ = transformer.transform([e], [0])
    _, yu = transformer.transform([meridian], [n])
    _, yb = transformer.transform([meridian], [s])

    return x_min_grid, y_max_grid, (xl[0], xr[0], yb[0], yu[0])


def compute_tile_range(tile_size, x_min_grid, y_max_grid, scan_bbox):
    """Descobre (h_min, h_max, v_min, v_max): o intervalo de índices de tile
    de UM nível que cobre scan_bbox, dado o tamanho do tile e a origem
    comum da grade."""
    tile_size_x, tile_size_y = tile_size
    xl, xr, yb, yu = scan_bbox

    # floor(), não int(): int() trunca em direção a zero, o que difere de
    # floor() para valores negativos (quando a área varrida cai a
    # oeste/norte da origem compartilhada). Sem floor() aqui, os índices dos
    # níveis mais finos deixam de ser múltiplos consistentes dos índices do
    # nível raiz nas bordas negativas.
    h_min = math.floor((xl - x_min_grid) / tile_size_x)
    h_max = math.floor((xr - x_min_grid) / tile_size_x)
    v_min = math.floor((y_max_grid - yu) / tile_size_y)
    v_max = math.floor((y_max_grid - yb) / tile_size_y)
    return h_min, h_max, v_min, v_max


def build_tiles(tile_size, x_min_grid, y_max_grid, h_min, h_max, v_min, v_max):
    """Gera os tiles (ix, iy, geometria) de UM nível para um intervalo de
    índices já calculado. Mesma lógica de _create_tiles no cube-builder."""
    tile_size_x, tile_size_y = tile_size
    tiles = []
    for ix in range(h_min, h_max + 1):
        x1 = x_min_grid + ix * tile_size_x
        x2 = x1 + tile_size_x
        for iy in range(v_min, v_max + 1):
            y1 = y_max_grid - iy * tile_size_y
            y2 = y1 - tile_size_y
            geom = Polygon([(x1, y2), (x2, y2), (x2, y1), (x1, y1), (x1, y2)])
            tiles.append((ix, iy, geom))
    return tiles


# --------------------------------------------------------------------------
# Nomenclatura hierárquica (quadkey-like)
# --------------------------------------------------------------------------
# Sufixo de cada nível filho: normalmente 1 letra só (a-z) representando a
# sub-célula (dx, dy) dentro do tile-pai, em vez de 2 dígitos ("dx" + "dy").
# Isso mantém o código curto mesmo com muitos níveis (ex.: --above alto).
# Suporta fatores (filhos por eixo) de até 5 (5x5=25 <= 26 letras); fatores
# maiores (incomuns) caem de volta no esquema numérico "dx+dy" de largura
# fixa, só para não estourar o alfabeto.
QUAD_ALPHABET = "abcdefghijklmnopqrstuvwxyz"


def _suffix_len(f):
    """Quantos caracteres o sufixo de um nível com fator `f` ocupa no código."""
    if f * f <= len(QUAD_ALPHABET):
        return 1
    return 2 * len(str(f - 1))


def _encode_suffix(dx, dy, f):
    if f * f <= len(QUAD_ALPHABET):
        return QUAD_ALPHABET[dy * f + dx]
    width = len(str(f - 1))
    return f"{dx:0{width}d}{dy:0{width}d}"


def _decode_suffix(chunk, f):
    if f * f <= len(QUAD_ALPHABET):
        idx = QUAD_ALPHABET.index(chunk)
        return idx % f, idx // f
    width = len(str(f - 1))
    return int(chunk[:width]), int(chunk[width:])


def encode_tile(ix, iy, level_index, factors, root_width=3):
    """Constrói o código hierárquico de um tile.

    level_index: 0 = nível raiz (mais grosso), 1 = filho direto, 2 = neto, ...
    factors: lista com a razão entre níveis consecutivos (ex.: [2, 2] para
             G->H->I, já que cada tile "grosso" cabe 2x2 do próximo nível)
    root_width: quantos dígitos usar para ix e para iy do nível raiz (ex.:
             1 -> "00","01","10","11" para uma raiz com só 4 tiles; ver
             generate_grids, que calcula isso a partir do total de tiles
             raiz gerados nesta execução)
    """
    # descobre os índices (ix, iy) de cada ancestral, subindo até a raiz
    anc_ix = [None] * (level_index + 1)
    anc_iy = [None] * (level_index + 1)
    anc_ix[level_index] = ix
    anc_iy[level_index] = iy
    for k in range(level_index - 1, -1, -1):
        f = factors[k]
        anc_ix[k] = anc_ix[k + 1] // f
        anc_iy[k] = anc_iy[k + 1] // f

    code = f"{anc_ix[0]:0{root_width}d}{anc_iy[0]:0{root_width}d}"
    for k in range(1, level_index + 1):
        f = factors[k - 1]
        dx = anc_ix[k] - anc_ix[k - 1] * f
        dy = anc_iy[k] - anc_iy[k - 1] * f
        code += _encode_suffix(dx, dy, f)
    return code


def decode_tile(code, factors, root_width=None):
    """Caminho inverso: devolve (ix, iy, level_index) na resolução do próprio tile.

    root_width: largura usada para ix/iy do nível raiz ao codificar (ver
    encode_tile). Se None, é autodetectada como a posição do primeiro
    caractere alfabético no código (raiz = só dígitos, sufixos = letras) —
    funciona para o caso comum (fatores <= 5); para fatores maiores, que
    caem no sufixo numérico de largura fixa, informe root_width manualmente."""
    if root_width is None:
        letter_pos = next((i for i, c in enumerate(code) if c.isalpha()), len(code))
        root_width = letter_pos // 2
    ix = int(code[0:root_width])
    iy = int(code[root_width:2 * root_width])
    pos = 2 * root_width
    level_index = 0
    for f in factors:
        suflen = _suffix_len(f)
        if pos + suflen > len(code):
            break
        dx, dy = _decode_suffix(code[pos:pos + suflen], f)
        pos += suflen
        ix = ix * f + dx
        iy = iy * f + dy
        level_index += 1
    return ix, iy, level_index


def is_within(child_code, parent_code):
    """True se child_code está contido em parent_code (prefixo hierárquico)."""
    return child_code != parent_code and child_code.startswith(parent_code)


def get_neighbors(code, factors, root_width=None):
    """Retorna os até 8 tiles vizinhos (mesmo nível) de um tile."""
    if root_width is None:
        letter_pos = next((i for i, c in enumerate(code) if c.isalpha()), len(code))
        root_width = letter_pos // 2
    ix, iy, level_index = decode_tile(code, factors, root_width=root_width)
    neighbors = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx == 0 and dy == 0:
                continue
            nix, niy = ix + dx, iy + dy
            if nix < 0 or niy < 0:
                continue  # fora da grade (borda), não existe vizinho válido
            neighbors.append(encode_tile(nix, niy, level_index, factors, root_width=root_width))
    return neighbors


# --------------------------------------------------------------------------
# Geração principal
# --------------------------------------------------------------------------
def generate_grids(levels, bbox=DEFAULT_BBOX, meridian=DEFAULT_MERIDIAN,
                    shape=DEFAULT_SHAPE, projection=DEFAULT_PROJECTION,
                    epsg=DEFAULT_EPSG, clip_path=None,
                    lat0=DEFAULT_LAT0, lat1=DEFAULT_LAT1, lat2=DEFAULT_LAT2,
                    origin_bbox=None):
    """levels: lista [(nome, resolucao_m), ...] do mais GROSSO para o mais FINO.
    lat0/lat1/lat2 só valem para a projeção 'aea' (ignorados em 'sinu').
    origin_bbox: veja compute_grid_origin — passe o bbox de uma região menor
    já "oficial" (ex.: Brasil) para que a grade de uma região maior (ex.:
    América do Sul) reproduza exatamente os mesmos vértices dela, em vez de
    recalcular uma origem própria a partir do bbox maior."""
    proj4 = build_proj4(projection, meridian, lat0, lat1, lat2)
    grid_crs = pyproj.CRS.from_proj4(proj4)
    transformer = pyproj.Transformer.from_crs(pyproj.CRS.from_proj4(SRC_CRS), grid_crs,
                                              always_xy=True)

    # tamanho do tile de referência para ancorar a origem: SEMPRE
    # ORIGIN_REF_RES (10m, a resolução da BDC_SM_V2/I original), não a
    # resolução do nível mais fino de `levels` — ver comentário em
    # ORIGIN_REF_RES.
    ref_tile_size = (ORIGIN_REF_RES * shape[0], ORIGIN_REF_RES * shape[1])

    x_min_grid, y_max_grid, scan_bbox = compute_grid_origin(
        bbox, meridian, ref_tile_size, transformer, lat0=lat0,
        origin_bbox=origin_bbox)

    # razão (factor) entre níveis consecutivos, do raiz para o mais fino
    factors = []
    for (_, r1), (_, r2) in zip(levels[:-1], levels[1:]):
        f = r1 / r2
        if not f.is_integer():
            raise ValueError(f"Resoluções {r1} e {r2} não têm razão inteira")
        factors.append(int(f))

    clip_geom = None
    if clip_path:
        clip_gdf = gpd.read_file(clip_path).to_crs(grid_crs)
        clip_geom = clip_gdf.unary_union

    # ix/iy são índices absolutos na malha compartilhada (ancorada em
    # origin_bbox, não necessariamente no bbox sendo gerado agora) e por
    # isso podem sair negativos — ex.: ao gerar uma região maior que o
    # origin_bbox para o lado esquerdo/superior. Isso quebra o formato fixo
    # "{ix:03d}" do código hierárquico (o sinal de menos rouba um dígito) e
    # produz nomes feios. Como só a GEOMETRIA precisa respeitar a malha
    # compartilhada (para bater com a grade original), os nomes são
    # deslocados para começar em 000000 no canto raiz (nível 0) desta
    # execução — preservando a relação pai/filho entre níveis (o deslocamento
    # de cada nível é o do nível raiz multiplicado pelo fator acumulado).
    #
    # O intervalo de índices (h_min..h_max, v_min..v_max) só é calculado a
    # partir do bbox/scan_bbox para o nível RAIZ. Os níveis mais finos
    # (MD, SM, ...) derivam o próprio intervalo multiplicando o do raiz pelo
    # fator acumulado — ou seja, cobrem exatamente a MESMA área dos tiles
    # raiz escolhidos, tile-pai inteiro por tile-pai inteiro, em vez de
    # escanear o bbox de novo (o que podia cortar um tile raiz na metade e
    # deixar uma faixa sem filhos MD/SM naquela borda).
    results = {}
    root_h_min = root_h_max = root_v_min = root_v_max = root_width = None
    cum_factor = 1
    for level_index, (name, res) in enumerate(levels):
        tile_size = (res * shape[0], res * shape[1])

        if level_index == 0:
            h_min, h_max, v_min, v_max = compute_tile_range(
                tile_size, x_min_grid, y_max_grid, scan_bbox)
            root_h_min, root_h_max = h_min, h_max
            root_v_min, root_v_max = v_min, v_max
            # largura do código do nível raiz: a mínima que caiba todos os
            # tiles raiz gerados agora (ex.: só 4 tiles -> 1 dígito -> "00",
            # "01", "10", "11"), em vez de sempre 3 dígitos fixos.
            root_span = max(root_h_max - root_h_min, root_v_max - root_v_min, 0)
            root_width = max(1, len(str(root_span)))
        else:
            cum_factor *= factors[level_index - 1]
            h_min, h_max = root_h_min * cum_factor, (root_h_max + 1) * cum_factor - 1
            v_min, v_max = root_v_min * cum_factor, (root_v_max + 1) * cum_factor - 1

        raw_tiles = build_tiles(tile_size, x_min_grid, y_max_grid,
                                 h_min, h_max, v_min, v_max)

        shift_x = root_h_min * cum_factor
        shift_y = root_v_min * cum_factor
        suflen = _suffix_len(factors[level_index - 1]) if level_index > 0 else 0

        rows = []
        for ix, iy, geom in raw_tiles:
            if clip_geom is not None and not geom.intersects(clip_geom):
                continue
            nix, niy = ix - shift_x, iy - shift_y
            code = encode_tile(nix, niy, level_index, factors, root_width=root_width)
            parent = code[:-suflen] if level_index > 0 else ""
            rows.append({"tile": code, "parent": parent, "ix": nix, "iy": niy,
                         "geometry": geom})

        gdf = gpd.GeoDataFrame(rows, geometry="geometry", crs=grid_crs)
        results[name] = gdf

    return results, grid_crs, epsg


def save_grid(gdf, name, outdir, fmt, epsg):
    os.makedirs(outdir, exist_ok=True)
    if fmt in ("shp", "both"):
        shp_path = os.path.join(outdir, f"{name}.shp")
        gdf.to_file(shp_path, driver="ESRI Shapefile")
        tag_epsg_in_prj(shp_path, epsg)
    if fmt in ("gpkg", "both"):
        gpkg_path = os.path.join(outdir, f"{name}.gpkg")
        gdf.to_file(gpkg_path, driver="GPKG", layer=name)


def resolve_replicate_source(spec, base_dir=None):
    """Resolve um preset interno para uma fonte de replicação."""
    if not spec:
        return None

    if spec in REPLICATE_PRESETS:
        preset = REPLICATE_PRESETS[spec]
        return {
            "name": preset["name"],
            "preset": spec,
            "bbox": preset.get("bbox"),
            "meridian": preset.get("meridian"),
            "lat0": preset.get("lat0"),
            "lat1": preset.get("lat1"),
            "lat2": preset.get("lat2"),
            "levels": preset.get("levels"),
        }

    available = ", ".join(sorted(REPLICATE_PRESETS))
    raise ValueError(f"Preset de replicação desconhecido: {spec}. Use um destes: {available}")


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def parse_level(s):
    name, res = s.split(":")
    return name, float(res)


def _level_name_above(first_name, i):
    """Nome do i-ésimo nível acima de `first_name`. Se `first_name` for uma
    letra maiúscula única (o esquema padrão: G, H, I, ...), anda `i` letras
    pra trás no alfabeto (G, --above 1..6 -> F, E, D, C, B, A). Além de 'A'
    (ou se `first_name` não for uma letra única), cai no sufixo numérico
    "_C{i}" de antes."""
    if len(first_name) == 1 and first_name.isalpha() and first_name.isupper():
        letter_ord = ord(first_name) - i
        if letter_ord >= ord("A"):
            return chr(letter_ord)
    return f"{first_name}_C{i}"


def add_levels_above(levels, above):
    """Insere `above` níveis mais GROSSOS antes do primeiro nível de `levels`,
    dobrando a resolução (1/4 dos tiles) a cada passo. Ex.: levels[0] = (G, 40)
    e above=3 -> D (320), E (160), F (80), seguidos dos níveis originais
    (G, H, I, ...) — ver _level_name_above."""
    if above <= 0:
        return levels
    first_name, first_res = levels[0]
    extra = [(_level_name_above(first_name, i), first_res * (2 ** i))
             for i in range(above, 0, -1)]
    return extra + levels


def main():
    ap = argparse.ArgumentParser(description="Gerador de grades hierárquicas estilo BDC")
    ap.add_argument("--level", action="append", type=parse_level, dest="levels",
                     help="nome:resolucao_em_metros, do mais grosso pro mais fino. "
                          "Pode repetir. Padrão: os 3 níveis oficiais BDC.")
    ap.add_argument("--above", type=int, default=0,
                     help="Insere N níveis mais GROSSOS que o primeiro nível "
                          "definido, dobrando o tile a cada passo (pirâmide "
                          "quadtree para cima). Padrão: 0 (nenhum).")
    ap.add_argument("--region", choices=list(REGIONS.keys()), default=None,
                     help=f"Preset de bbox/meridiano/paralelos padrão. Padrão: "
                          f"'{DEFAULT_REGION}'. --bbox/--meridian/--lat0/--lat1/"
                          f"--lat2, se informados, têm prioridade sobre --region.")
    ap.add_argument("--bbox", nargs=4, type=float, metavar=("W", "S", "E", "N"),
                     default=None)
    ap.add_argument("--meridian", type=float, default=None)
    ap.add_argument("--lat0", type=float, default=None,
                     help="Latitude de origem da projeção Albers (só 'aea').")
    ap.add_argument("--lat1", type=float, default=None,
                     help="1º paralelo padrão da projeção Albers (só 'aea').")
    ap.add_argument("--lat2", type=float, default=None,
                     help="2º paralelo padrão da projeção Albers (só 'aea').")
    ap.add_argument("--shape", nargs=2, type=int, default=list(DEFAULT_SHAPE))
    ap.add_argument("--projection", choices=["aea", "sinu"], default=DEFAULT_PROJECTION)
    ap.add_argument("--epsg", type=int, default=DEFAULT_EPSG,
                     help="Rótulo/identificador da projeção (não precisa ser um "
                          "EPSG oficial registrado, igual ao esquema da BDC).")
    ap.add_argument("--format", choices=["shp", "gpkg", "both"], default="gpkg")
    ap.add_argument("--outdir", default=None,
                     help="Pasta de saída. Padrão: ./output ou ./output/<preset>")
    ap.add_argument("--clip", default=None,
                     help="Vetor (shp/gpkg/geojson) para recortar as grades "
                          "(ex.: contorno do Brasil), reproduzindo exatamente "
                          "o conjunto de tiles originais.")
    ap.add_argument("--tile-info", default=None,
                     help="Não gera nada: apenas decodifica um código de tile "
                          "e mostra pai/vizinhos.")
    ap.add_argument("--replicate", default=None,
                     help="Replica uma grade exemplo a partir de um preset interno "
                          "(bdc, central_america, moz).")
    args = ap.parse_args()

    levels = args.levels if args.levels else DEFAULT_LEVELS
    levels = add_levels_above(levels, args.above)

    replicate_source = None
    if args.replicate:
        replicate_source = resolve_replicate_source(args.replicate, base_dir=os.getcwd())

    if args.replicate and not args.levels and replicate_source and replicate_source.get("levels"):
        levels = replicate_source["levels"]

    if args.tile_info:
        factors = []
        for (_, r1), (_, r2) in zip(levels[:-1], levels[1:]):
            factors.append(int(r1 / r2))
        ix, iy, lvl = decode_tile(args.tile_info, factors)
        print(f"tile={args.tile_info} nivel={lvl} ({levels[lvl][0]}) ix={ix} iy={iy}")
        if lvl > 0:
            suflen = _suffix_len(factors[lvl - 1])
            print(f"pai: {args.tile_info[:-suflen]}")
        print("vizinhos:", get_neighbors(args.tile_info, factors))
        return

    if args.replicate and args.bbox is None and args.region is None and args.meridian is None and args.lat0 is None and args.lat1 is None and args.lat2 is None:
        if replicate_source and replicate_source.get("bbox") is not None:
            bbox = tuple(replicate_source["bbox"])
            meridian = replicate_source.get("meridian", DEFAULT_MERIDIAN)
            lat0 = replicate_source.get("lat0", DEFAULT_LAT0)
            lat1 = replicate_source.get("lat1", DEFAULT_LAT1)
            lat2 = replicate_source.get("lat2", DEFAULT_LAT2)
            origin_bbox = None
        else:
            raise ValueError("O preset de replicação não contém parâmetros de região válidos.")
    else:
        region = REGIONS[args.region or DEFAULT_REGION]
        bbox = tuple(args.bbox) if args.bbox is not None else tuple(region["bbox"])
        meridian = args.meridian if args.meridian is not None else region["meridian"]
        lat0 = args.lat0 if args.lat0 is not None else region["lat0"]
        lat1 = args.lat1 if args.lat1 is not None else region["lat1"]
        lat2 = args.lat2 if args.lat2 is not None else region["lat2"]
        origin_region_name = region.get("origin_region")
        origin_bbox = REGIONS[origin_region_name]["bbox"] if origin_region_name else None

    outdir = args.outdir
    if outdir is None:
        if replicate_source is not None:
            outdir = os.path.join("./output", replicate_source["name"])
        else:
            outdir = "./output"

    grids, grid_crs, epsg = generate_grids(
        levels, bbox=bbox, meridian=meridian,
        shape=tuple(args.shape), projection=args.projection,
        epsg=args.epsg, clip_path=args.clip,
        lat0=lat0, lat1=lat1, lat2=lat2, origin_bbox=origin_bbox)

    for name, gdf in grids.items():
        save_grid(gdf, name, outdir, args.format, epsg)
        print(f"{name}: {len(gdf)} tiles -> {outdir}/{name}.*")


if __name__ == "__main__":
    main()