//! # asperity-core
//!
//! Análisis Probabilístico de Peligro Sísmico (PSHA). `core` sin I/O.
//! Reusa el kernel de GMPEs de `tremor-core` y la recurrencia G-R de
//! `omori-core` (path-dep, patrón `nowcast`).
//!
//! Módulos:
//! - [`recurrence`]: Gutenberg-Richter doblemente truncada; `GutenbergRichter::from_catalog`
//!   la ajusta desde un catálogo real vía `omori::gr`.
//! - [`source`]: fuente sísmica — trait [`source::Source`] con
//!   [`source::PointSource`], [`source::AreaSource`] (zona sismogénica,
//!   discretizada en grilla) y [`source::FaultSource`] (geometría fija de
//!   `tremor_core::distance::Rupture`).
//! - [`stats`]: CDF normal (para P(Y>y|M,R)).
//! - [`hazard`]: integral de peligro Cornell-McGuire (suma sobre fuentes,
//!   magnitud y distancia) → curva de peligro; inversión a nivel-por-período-
//!   de-retorno.
//! - [`uhs`]: espectro de amenaza uniforme (UHS).
//! - [`disagg`]: desagregación M-R-ε de la tasa de excedencia en un nivel.
//! - [`chile`]: zonación sísmica REAL de Chile (113 fallas corticales + 4
//!   zonas interfase + 20 sub-zonas intraslab — 4 zonas × 5 bandas de
//!   profundidad real), transcrita del modelo GEM SARA v1.0 (`ssm.xml`, CC
//!   BY-SA 4.0) — ver metodología completa en el docstring del módulo.
//! - [`scalerel`]: escalamiento magnitud→área de ruptura (v2) — Wells &
//!   Coppersmith 1994 (cortical) y Strasser et al. 2010 (interfase/intraslab),
//!   coeficientes verificados contra `openquake.hazardlib`.
//!
//! Fuera de v1 (ver `CLAUDE.md`): mapas de peligro sobre grilla (vía
//! `surtgis`), árbol lógico de incertidumbre epistémica.

pub mod chile;
pub mod disagg;
pub mod hazard;
pub mod recurrence;
pub mod scalerel;
pub mod source;
pub mod stats;
pub mod uhs;

pub use recurrence::GutenbergRichter;
pub use source::{AreaScaling, AreaSource, FaultSource, PointSource, Source};

// Reexport del kernel de GMPEs para comodidad de los consumidores.
pub use tremor_core::gmpe;
