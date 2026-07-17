//! Integral de peligro sísmico (Cornell-McGuire).

use crate::source::Source;
use crate::stats::normal_cdf;
use tremor_core::gmpe::{Gmpe, Im};

/// Curva de peligro: tasa anual de excedencia de `im` en cada nivel de
/// `levels`, sumando sobre todas las `sources` (zonas + fallas, heterogéneas)
/// y, dentro de cada una, sobre sus bines de magnitud (G-R) y su
/// distribución de distancia fuente-sitio.
///
/// λ(Y>y) = Σ_fuente Σ_M ν(M) Σ_R w(R) · P(Y>y | M, R), con P desde la GMPE
/// lognormal de `tremor` — una única GMPE para todas las fuentes en v1
/// (mezclar GMPEs por régimen tectónico/fuente queda para v2).
pub fn hazard_curve<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    site: (f64, f64, f64),
    im: Im,
    levels: &[f64],
    dm: f64,
) -> Vec<f64> {
    let (slon, slat, vs30) = site;
    // Por fuente, por bin de magnitud: (M, ν(M), distribución de distancia a
    // esa M — que puede depender de M, ver [`crate::source::FaultSource`]).
    // Independiente del nivel `y`, se reusa para cada elemento de `levels`.
    type MagBin = (f64, f64, Vec<(f64, f64)>);
    let per_source: Vec<Vec<MagBin>> = sources
        .iter()
        .map(|s| {
            s.gr()
                .bin_rates(dm)
                .into_iter()
                .map(|(m, nu_m)| (m, nu_m, s.distance_distribution(slon, slat, m)))
                .collect()
        })
        .collect();

    levels
        .iter()
        .map(|&y| {
            let ln_y = y.ln();
            per_source
                .iter()
                .map(|mag_bins| {
                    mag_bins
                        .iter()
                        .map(|(m, nu_m, dists)| {
                            dists
                                .iter()
                                .map(|&(w, r)| {
                                    let pred = gmpe.predict(im, *m, r, vs30);
                                    let z = (ln_y - pred.ln_median) / pred.sigma();
                                    w * nu_m * (1.0 - normal_cdf(z))
                                })
                                .sum::<f64>()
                        })
                        .sum::<f64>()
                })
                .sum()
        })
        .collect()
}

/// Suma elemento a elemento varias curvas de peligro ya calculadas — la
/// integral de Cornell-McGuire es lineal en las fuentes, así que combinar
/// grupos de fuentes evaluados con **distinta GMPE** (p. ej. corteza vs
/// interfase vs intraslab, ver `chile::chile_hazard_curve`) da el mismo
/// resultado que si `hazard_curve` aceptara una GMPE por fuente (v2).
/// `curves` no puede estar vacío y todas deben tener el mismo largo.
pub fn sum_curves(curves: &[Vec<f64>]) -> Vec<f64> {
    let n = curves[0].len();
    debug_assert!(curves.iter().all(|c| c.len() == n));
    (0..n).map(|i| curves.iter().map(|c| c[i]).sum()).collect()
}

/// Período de retorno (años) para una tasa anual de excedencia.
pub fn return_period(annual_rate: f64) -> f64 {
    if annual_rate <= 0.0 {
        f64::INFINITY
    } else {
        1.0 / annual_rate
    }
}

/// Nivel de `im` con período de retorno objetivo, por interpolación log-log
/// sobre la curva de peligro (`levels` ascendente, `curve` monótona no
/// creciente en `levels` — su forma natural). `None` si `return_years` no es
/// finito y positivo, o si la tasa objetivo cae fuera del rango cubierto por
/// `curve` (no se extrapola).
pub fn level_at_return_period(levels: &[f64], curve: &[f64], return_years: f64) -> Option<f64> {
    if levels.len() != curve.len() || levels.len() < 2 || !return_years.is_finite() || return_years <= 0.0 {
        return None;
    }
    let target = 1.0 / return_years;
    for (w_levels, w_curve) in levels.windows(2).zip(curve.windows(2)) {
        let (y0, y1) = (w_levels[0], w_levels[1]);
        let (r0, r1) = (w_curve[0], w_curve[1]);
        let in_bracket = (r0 >= target && target >= r1) || (r0 <= target && target <= r1);
        if !in_bracket {
            continue;
        }
        if r0 == r1 {
            return Some(0.5 * (y0 + y1));
        }
        if r0 <= 0.0 || r1 <= 0.0 {
            // El peligro se satura en 0 en este tramo: la ley de potencia
            // local (log-log) no está definida, interpola lineal en tasa.
            let t = (target - r0) / (r1 - r0);
            return Some(y0 + t * (y1 - y0));
        }
        let (lr0, lr1) = (r0.ln(), r1.ln());
        let (ly0, ly1) = (y0.ln(), y1.ln());
        let t = (target.ln() - lr0) / (lr1 - lr0);
        return Some((ly0 + t * (ly1 - ly0)).exp());
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recurrence::GutenbergRichter;
    use crate::source::PointSource;
    use tremor_core::gmpe::GenericAttenuation;

    fn demo_source() -> PointSource {
        PointSource {
            lon: -71.0,
            lat: -33.0,
            depth: 30.0,
            gr: GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 8.0 },
        }
    }

    #[test]
    fn hazard_decreases_with_level() {
        let src = demo_source();
        let curve = hazard_curve(
            &GenericAttenuation,
            &[&src as &dyn Source],
            (-71.2, -33.0, 600.0),
            Im::Pga,
            &[0.05, 0.1, 0.2, 0.5],
            0.1,
        );
        assert!(curve[0] > 0.0);
        for w in curve.windows(2) {
            assert!(w[0] >= w[1], "curva no monótona: {curve:?}");
        }
    }

    #[test]
    fn sum_curves_adds_elementwise() {
        let a = vec![1.0, 2.0, 3.0];
        let b = vec![0.5, 0.5, 0.5];
        let c = vec![0.0, 1.0, 2.0];
        assert_eq!(sum_curves(&[a, b, c]), vec![1.5, 3.5, 5.5]);
    }

    #[test]
    fn return_period_inverse_of_rate() {
        assert!((return_period(0.002) - 500.0).abs() < 1e-6);
        assert!(return_period(0.0).is_infinite());
    }

    #[test]
    fn multiple_sources_sum_hazard() {
        // Dos fuentes idénticas deben duplicar exactamente la tasa de una sola
        // (la integral es lineal en las fuentes).
        let src = demo_source();
        let site = (-71.2, -33.0, 600.0);
        let levels = [0.1, 0.2];
        let one = hazard_curve(&GenericAttenuation, &[&src as &dyn Source], site, Im::Pga, &levels, 0.1);
        let two = hazard_curve(
            &GenericAttenuation, &[&src as &dyn Source, &src as &dyn Source], site, Im::Pga, &levels, 0.1,
        );
        for (o, t) in one.iter().zip(&two) {
            assert!((t - 2.0 * o).abs() / o < 1e-9, "one={o} two={t}");
        }
    }

    #[test]
    fn level_at_return_period_recovers_bracketed_value() {
        let levels = [0.05, 0.1, 0.2, 0.5];
        let src = demo_source();
        let curve = hazard_curve(
            &GenericAttenuation, &[&src as &dyn Source], (-71.2, -33.0, 600.0), Im::Pga, &levels, 0.1,
        );
        // Período de retorno del segundo nivel exacto debe devolver ese nivel.
        let ry = return_period(curve[1]);
        let y = level_at_return_period(&levels, &curve, ry).unwrap();
        assert!((y - levels[1]).abs() / levels[1] < 1e-6, "y={y} esperado={}", levels[1]);
    }

    #[test]
    fn level_at_return_period_none_outside_range() {
        let levels = [0.05, 0.1];
        let curve = [0.01, 0.005];
        assert!(level_at_return_period(&levels, &curve, 1.0 / 0.02).is_none()); // tasa mayor a toda la curva
        assert!(level_at_return_period(&levels, &curve, 1.0 / 0.001).is_none()); // tasa menor a toda la curva
    }
}
