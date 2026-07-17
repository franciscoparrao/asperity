//! Espectro de amenaza uniforme (UHS): nivel de cada período espectral con
//! igual período de retorno objetivo — el insumo directo de NCh433.

use crate::hazard::{hazard_curve, level_at_return_period};
use crate::source::Source;
use tremor_core::gmpe::{Gmpe, Im, SaPeriod};

/// Espectro de amenaza uniforme: para PGA y cada período de `sa_periods`,
/// calcula la curva de peligro y la invierte al nivel con período de retorno
/// `return_years`. `levels` son los niveles de IM sobre los que se computa
/// cada curva antes de interpolar (deben cubrir el rango de interés — el
/// mismo `levels` sirve para todos los períodos si sus unidades son
/// comparables, p. ej. todo en g).
///
/// Devuelve `(Im, Option<nivel>)` en el orden `Pga` seguido de `sa_periods`;
/// `None` si `return_years` cae fuera del rango que cubre `levels` para ese
/// período (ver [`level_at_return_period`]).
pub fn uniform_hazard_spectrum<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    site: (f64, f64, f64),
    sa_periods: &[SaPeriod],
    levels: &[f64],
    return_years: f64,
    dm: f64,
) -> Vec<(Im, Option<f64>)> {
    let mut ims = vec![Im::Pga];
    ims.extend(sa_periods.iter().map(|&p| Im::Sa(p)));

    ims.into_iter()
        .filter(|&im| gmpe.supports(im))
        .map(|im| {
            let curve = hazard_curve(gmpe, sources, site, im, levels, dm);
            (im, level_at_return_period(levels, &curve, return_years))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recurrence::GutenbergRichter;
    use crate::source::PointSource;
    use tremor_core::gmpe::bssa14::Bssa14;

    #[test]
    fn uhs_covers_pga_and_periods() {
        let src = PointSource {
            lon: -71.0,
            lat: -33.0,
            depth: 30.0,
            gr: GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 8.0 },
        };
        let sources: Vec<&dyn Source> = vec![&src];
        let levels: Vec<f64> = (1..=200).map(|i| i as f64 * 0.005).collect();
        let spectrum = uniform_hazard_spectrum(
            &Bssa14::default(), &sources, (-71.2, -33.0, 500.0),
            &[SaPeriod::T0_3, SaPeriod::T1_0], &levels, 475.0, 0.2,
        );
        assert_eq!(spectrum.len(), 3);
        assert_eq!(spectrum[0].0, Im::Pga);
        for (im, level) in &spectrum {
            let l = level.unwrap_or_else(|| panic!("{im:?} sin nivel dentro del rango"));
            assert!(l > 0.0);
        }
    }
}
