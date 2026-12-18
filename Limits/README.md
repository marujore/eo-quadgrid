# Limits

## `equi7_sa_zone.gpkg`

Polygon of the **South America (SA) zone of the Equi7Grid**, used by
`gridgen.py` as the default limit (`--limit`). Only its bounding box, projected
to the BDC Albers, sets the extent of the generated grid.

- **Source:** Equi7Grid, © TU Wien (Research Group Remote Sensing, Department
  of Geodesy and Geoinformation) — <https://github.com/TUW-GEO/Equi7Grid>
- **License:** the Equi7Grid grid and geometry files are licensed under the
  [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/)
  (*Equi7Grid V14 License*). The Equi7Grid software is MIT-licensed.
- **Changes made:** the SA zone geometry (`sa_zone`) was extracted from the
  Equi7Grid package data and saved as a GeoPackage (EPSG:4326, one feature,
  attribute `name = "SA"`). The geometry was not modified.

Reference: Bauer-Marschallinger, B., Sabel, D., & Wagner, W. (2014).
Optimisation of global grids for high-resolution remote sensing data.
*Computers & Geosciences*, 72, 84–93. <https://doi.org/10.1016/j.cageo.2014.07.005>

The CC BY 4.0 terms apply to this file only; the rest of eo-quadgrid is under the
license in the repository's `LICENSE` file.
