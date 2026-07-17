//! Escalamiento magnitud→área de ruptura (v2).
//!
//! V1 usaba una geometría de ruptura FIJA para toda magnitud dentro de una
//! fuente — documentado como simplificación deliberada en `source.rs` y
//! `chile.rs`, y cuantificado en `validation/README.md`: sin esto, asperity
//! subestimaba el peligro real 1.4x-2.6x según nivel de PGA en Santiago
//! (validado contra OpenQuake sobre las mismas fuentes reales de Chile).
//!
//! Coeficientes transcritos y verificados directamente contra el código
//! fuente de referencia de `openquake.hazardlib` (no de memoria ni de la
//! publicación original sin verificar — mismo criterio que `tremor::gmpe`):
//! - [`MagAreaScaling::WellsCoppersmith1994`][]: `hazardlib/scalerel/wc1994.py`
//!   (`WC1994.get_median_area`), transcribiendo Wells & Coppersmith 1994,
//!   Bull. Seism. Soc. Am. 84(4), 974-1002.
//! - [`MagAreaScaling::StrasserInterface`][] / [`MagAreaScaling::StrasserIntraslab`][]:
//!   `hazardlib/scalerel/strasser2010.py` (`get_median_area`), transcribiendo
//!   Strasser, Arango & Bommer 2010, Seismological Research Letters 81(6),
//!   941-950, doi:10.1785/gssrl.81.6.941.
//!
//! `rupture_dimensions_km` replica exactamente la lógica de
//! `hazardlib/source/simple_fault.py::_get_rupture_dimensions` (usada
//! también por `complex_fault.py` para el área): largo = √(área·aspect_ratio),
//! ancho = área/largo; si el área ya excede el plano completo, usar el plano
//! completo; si una dimensión excede su máximo real, recortarla y
//! reescalar la otra para conservar el área.

use tremor_core::gmpe::FaultMechanism;

/// Relación de escalamiento magnitud→área de ruptura.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MagAreaScaling {
    /// Wells & Coppersmith (1994), fuentes corticales. El área depende del
    /// mecanismo de falla (rumbo/inversa/normal/no especificado).
    WellsCoppersmith1994 { mechanism: FaultMechanism },
    /// Strasser, Arango & Bommer (2010), subducción interfase.
    StrasserInterface,
    /// Strasser, Arango & Bommer (2010), subducción intraslab.
    StrasserIntraslab,
    /// Área de ruptura FIJA, independiente de la magnitud — para fuentes de
    /// "evento característico" donde el área ya se conoce de antemano (p.
    /// ej. una ruptura de plano completo conocida) en vez de derivarla de
    /// una relación empírica M→área. Uso real: reproducir PEER (2010)
    /// Report 2010/106 Test Set 1 Case 1 (`asperity-core/tests/peer_2010_106_set1_case1.rs`),
    /// donde el área real (Log(A)=M-4, su propia Table 3.1 — DISTINTA de
    /// Wells & Coppersmith) ya está fijada por diseño del caso.
    Fixed { area_km2: f64 },
    /// Relación log-lineal genérica `Log(A) = a + b·M` (área en km²), para
    /// reproducir directamente una relación M→área publicada que no coincide
    /// con ninguna de las anteriores. Uso real: PEER (2010) Report 2010/106
    /// Test Set 1 Case 5 (`asperity-core/tests/peer_2010_106_set1_case5.rs`),
    /// donde M varía (5.0–6.5, a diferencia de Case 1) y su propia Table 3.1
    /// da `Log(A) = M - 4` (a=-4.0, b=1.0) — la misma relación de área que
    /// Case 1 pero ahora sí M-dependiente porque M ya no es fija.
    LogLinear { a: f64, b: f64 },
}

impl MagAreaScaling {
    /// Área mediana de ruptura (km²) a la magnitud `mag` (ignorada si
    /// `self` es [`MagAreaScaling::Fixed`]).
    pub fn area_km2(&self, mag: f64) -> f64 {
        if let Self::Fixed { area_km2 } = self {
            return *area_km2;
        }
        let (a, b) = match self {
            Self::WellsCoppersmith1994 { mechanism } => match mechanism {
                FaultMechanism::StrikeSlip => (-3.42, 0.90),
                FaultMechanism::Reverse => (-3.99, 0.98),
                FaultMechanism::Normal => (-2.87, 0.82),
                FaultMechanism::Unspecified => (-3.49, 0.91),
            },
            Self::StrasserInterface => (-3.476, 0.952),
            Self::StrasserIntraslab => (-3.225, 0.89),
            Self::LogLinear { a, b } => (*a, *b),
            Self::Fixed { .. } => unreachable!(),
        };
        10f64.powf(a + b * mag)
    }

    /// Largo y ancho de ruptura (km) a la magnitud `mag`, dado el
    /// `aspect_ratio` (largo/ancho) de la fuente y su tamaño máximo real
    /// (`max_length_km`, `max_width_km` — el plano completo de la falla o
    /// zona). Replica `hazardlib/source/simple_fault.py::_get_rupture_dimensions`.
    pub fn rupture_dimensions_km(
        &self,
        mag: f64,
        aspect_ratio: f64,
        max_length_km: f64,
        max_width_km: f64,
    ) -> (f64, f64) {
        let area = self.area_km2(mag);
        if area >= max_length_km * max_width_km {
            return (max_length_km, max_width_km);
        }
        let mut length = (area * aspect_ratio).sqrt();
        let mut width = area / length;
        if width > max_width_km {
            length *= width / max_width_km;
            width = max_width_km;
        } else if length > max_length_km {
            width *= length / max_length_km;
            length = max_length_km;
        }
        (length, width)
    }
}

/// Clasifica el mecanismo de falla desde el `rake` (grados) con la
/// convención PROPIA de Wells & Coppersmith 1994 (`hazardlib/scalerel/wc1994.py`)
/// — **distinta** de la que usa BSSA14 (`tremor_core::gmpe::bssa14`, vía
/// `boore_2014.py`: rumbo si \|rake\|≤30 o ≥150). WC1994 usa \|rake\|≤45 (o
/// ≥135) para rumbo, `rake>0` inversa, resto normal. La diferencia no es
/// cosmética: de las 113 fallas corticales de Chile, 49 tienen rake exacto en
/// el límite (45°, -45°, -135°) donde ambas convenciones difieren.
pub fn wc1994_mechanism_from_rake(rake_deg: f64) -> FaultMechanism {
    if (-45.0..=45.0).contains(&rake_deg) || rake_deg >= 135.0 || rake_deg <= -135.0 {
        FaultMechanism::StrikeSlip
    } else if rake_deg > 0.0 {
        FaultMechanism::Reverse
    } else {
        FaultMechanism::Normal
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_area_ignores_magnitude() {
        let msr = MagAreaScaling::Fixed { area_km2: 316.23 };
        assert_eq!(msr.area_km2(4.0), 316.23);
        assert_eq!(msr.area_km2(9.6), 316.23);
    }

    #[test]
    fn wc1994_area_matches_hazardlib_reference() {
        // WC1994.get_median_area(6.5, rake=0) en hazardlib (rumbo): 10^(-3.42+0.90*6.5).
        let msr = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::StrikeSlip };
        let area = msr.area_km2(6.5);
        assert!((area - 10f64.powf(-3.42 + 0.90 * 6.5)).abs() < 1e-9);

        let rev = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::Reverse };
        assert!((rev.area_km2(7.0) - 10f64.powf(-3.99 + 0.98 * 7.0)).abs() < 1e-9);

        let nor = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::Normal };
        assert!((nor.area_km2(6.0) - 10f64.powf(-2.87 + 0.82 * 6.0)).abs() < 1e-9);
    }

    #[test]
    fn strasser_area_matches_hazardlib_reference() {
        let inter = MagAreaScaling::StrasserInterface;
        assert!((inter.area_km2(8.5) - 10f64.powf(-3.476 + 0.952 * 8.5)).abs() < 1e-9);

        let slab = MagAreaScaling::StrasserIntraslab;
        assert!((slab.area_km2(7.0) - 10f64.powf(-3.225 + 0.89 * 7.0)).abs() < 1e-9);
    }

    #[test]
    fn rupture_dimensions_conserve_area_when_unclipped() {
        let msr = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::Reverse };
        let (l, w) = msr.rupture_dimensions_km(6.0, 1.5, 200.0, 100.0);
        let area = msr.area_km2(6.0);
        assert!((l * w - area).abs() / area < 1e-9);
        assert!((l / w - 1.5).abs() < 1e-9, "aspect ratio no respetado: {l}/{w}");
    }

    #[test]
    fn rupture_dimensions_clip_to_full_plane_when_area_too_big() {
        let msr = MagAreaScaling::StrasserInterface;
        // M9.6: area gigante, debe saturar al plano completo del segmento.
        let (l, w) = msr.rupture_dimensions_km(9.6, 1.0, 300.0, 100.0);
        assert_eq!((l, w), (300.0, 100.0));
    }

    #[test]
    fn rupture_dimensions_reshape_conserving_area_when_width_clipped() {
        // Area chica pero aspect_ratio grande fuerza un ancho > max_width;
        // debe recortar el ancho y alargar el largo, conservando el area.
        let msr = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::StrikeSlip };
        let max_width = 5.0;
        let (l, w) = msr.rupture_dimensions_km(7.5, 0.1, 500.0, max_width);
        let area = msr.area_km2(7.5);
        assert_eq!(w, max_width);
        assert!((l * w - area).abs() / area < 1e-9);
    }

    #[test]
    fn wc1994_mechanism_matches_hazardlib_boundary() {
        assert_eq!(wc1994_mechanism_from_rake(180.0), FaultMechanism::StrikeSlip);
        assert_eq!(wc1994_mechanism_from_rake(45.0), FaultMechanism::StrikeSlip);
        assert_eq!(wc1994_mechanism_from_rake(-45.0), FaultMechanism::StrikeSlip);
        assert_eq!(wc1994_mechanism_from_rake(-135.0), FaultMechanism::StrikeSlip);
        assert_eq!(wc1994_mechanism_from_rake(90.0), FaultMechanism::Reverse);
        assert_eq!(wc1994_mechanism_from_rake(-90.0), FaultMechanism::Normal);
    }
}
