# asperity

Análisis Probabilístico de Peligro Sísmico (PSHA) en Rust.
Prioridad #3 de la sub-familia sísmica.

**Reusa el ecosistema de verdad:** `asperity-core` depende de `tremor-core`
(path-dep) y calcula el peligro sobre el trait `Gmpe` de tremor (GMPEs
publicadas y validadas: BSSA14, ASK14, Montalva 2017 — ya no placeholder).
Los parámetros de recurrencia Gutenberg-Richter pueden venir de `omori` en
uso real (`GutenbergRichter::from_catalog`, b-value Tinti-Mulargia).

## Estado

Kernel PSHA funcional y testeado (17 tests, `cargo test`).

Implementado:
- Recurrencia Gutenberg-Richter doblemente truncada (`bin_rates`), ajustable
  desde un catálogo real vía `omori::gr` (`GutenbergRichter::from_catalog`).
- Modelo de fuentes vía el trait `Source`: `PointSource`, `AreaSource` (zona
  sismogénica poligonal, discretizada en grilla — distribución de distancia
  real, no un solo punto) y `FaultSource` (geometría fija de
  `tremor_core::distance::Rupture` — Rjb/Rrup reales, sin escalamiento
  magnitud→área de ruptura todavía).
- Integral de peligro Cornell-McGuire (`hazard::hazard_curve`): suma sobre
  fuentes heterogéneas (`&[&dyn Source]`) × bines de magnitud (G-R) × la
  distribución de distancia de cada fuente, para cualquier IM de `tremor`
  (PGA, PGV, SA).
- CDF normal (aprox. A&S 7.1.26) para P(Y>y | M,R) desde la GMPE lognormal.
- Período de retorno e inversión curva→nivel (`hazard::level_at_return_period`).
- Espectro de amenaza uniforme (`uhs::uniform_hazard_spectrum`).
- Desagregación M-R-ε (`disagg::disaggregate`) — invariante probado: la tasa
  desagregada suma exactamente la de `hazard_curve` en el mismo nivel.

Pendiente v1 (ver `CLAUDE.md` y `PROMPT_INICIO.md`):
- Modelo de fuentes Chile real (zonación SERNAGEOMIN/GEM regional) — hoy el
  modelo de fuentes es genérico, sin datos de zonificación chilena cargados.
- Mapas de peligro sobre grilla de sitios (reusar `surtgis`).
- Validación numérica vs OpenQuake (test suite PEER PSHA) con harness en `validation/`.
- v2: escalamiento M→área de ruptura en `FaultSource` (Wells & Coppersmith),
  árbol lógico de incertidumbre epistémica.

## Uso

```sh
cargo run -p asperity-cli -- <src_lon> <src_lat> <depth> <a> <b> <mmin> <mmax> <site_lon> <site_lat> <vs30>
cargo test
```

El CLI solo expone fuente puntual por ahora; `AreaSource`/`FaultSource` se
usan desde la librería (`asperity_core::source`).

## Licencia

El código se distribuye bajo MIT o Apache-2.0, a elección de quien lo use (`LICENSE-MIT`, `LICENSE-APACHE`).

### Datos de terceros

- `validation/data/ssm_chile.xml`: subconjunto del modelo GEM SARA v1.0, CC BY-SA 4.0 (ver `validation/data/LICENSE-SARA.md`).
- PEER Report 2010/106 (Thomas, Wong y Abrahamson 2010): se usa como referencia de validación y se descarga desde https://peer.berkeley.edu/publications/2010-106; no se incluye en el repositorio.

## Citación

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25545544.svg)](https://doi.org/10.5281/zenodo.25545544)

Parra, F. (2026). asperity: probabilistic seismic hazard analysis (PSHA) in Rust (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25545544

GitHub muestra la cita en formato APA y BibTeX desde `CITATION.cff` («Cite this repository»).
