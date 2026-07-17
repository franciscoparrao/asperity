Restaura el contexto de asperity.

asperity es el #3 de la sub-familia sísmica (PSHA). Reusa `tremor-core::gmpe`
(GMPEs publicadas y validadas — BSSA14, ASK14, Montalva 2017; ya NO
placeholder) y `omori-core::gr` (recurrencia G-R desde catálogo real) vía
path-dep. El kernel PSHA (fuentes punto/área/falla, integral Cornell-McGuire,
UHS, desagregación M-R-ε) está implementado y testeado (17 tests). Antes de
escribir, lee `CLAUDE.md` (scope V1 congelado), `README.md` (estado
detallado) y `crates/asperity-core/src/hazard.rs`, y corre `cargo test`.

Plan (lo que queda del scope V1):

1. Modelo de fuentes Chile real: cargar una zonación real (SERNAGEOMIN / GEM
   regional / SSHAC) como `AreaSource`/`FaultSource` — hoy el modelo de
   fuentes es genérico (geometría + G-R arbitrarios), sin datos chilenos
   cargados. Necesita fuente de datos (shapefile/GeoJSON de zonas + fallas).
2. Mapas de peligro sobre grilla de sitios, reusando `surtgis` (patrón
   `tremor vs30`: leer/escribir GeoTIFF).
3. Validar curvas de peligro contra **OpenQuake** (test suite PEER PSHA) con
   un harness en `validation/` (patrón `tremor/validation/shakemap_parity.py`).
4. v2 (fuera de scope V1, no tocar todavía): escalamiento magnitud→área de
   ruptura en `FaultSource` (Wells & Coppersmith) — hoy toda M de la G-R ve
   la misma geometría de falla fija; árbol lógico de incertidumbre epistémica.

Estilo de la familia: core sin I/O, tests deterministas, reuso de motores
hermanos vía path-dep (patrón `nowcast`). Al terminar, actualiza la bitácora
del `CLAUDE.md` y guarda el contexto. Nombre provisional — no toca aún
crates.io. El #4 (fragility) queda para después: se apoyará en estas curvas
de peligro + el dataset de exposición.
