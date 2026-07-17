//! Desagregación del peligro por (M, R, ε).

use crate::source::Source;
use crate::stats::normal_cdf;
use tremor_core::gmpe::{Gmpe, Im};

/// Contribución de un bin (M, R, ε) a la tasa de excedencia total en `level`.
#[derive(Debug, Clone, Copy)]
pub struct DisaggBin {
    pub mag: f64,
    pub dist_km: f64,
    /// Centro del bin de ε (desviaciones estándar sobre la mediana lognormal).
    pub epsilon: f64,
    /// Tasa anual (mismas unidades que [`crate::hazard::hazard_curve`]) que
    /// aporta este bin a la excedencia de `im > level`.
    pub rate: f64,
    /// Fracción de la tasa total en `level` que aporta este bin (suma 1.0
    /// sobre todos los bins devueltos, salvo tasa total nula).
    pub fraction: f64,
}

/// Desagrega la tasa de excedencia de `im > level` en bines (M, R, ε).
///
/// Para cada combinación fuente/M/R, el ε que produce exactamente `level` es
/// `z0 = (ln(level) − ln_mediana) / σ`; el aporte de un bin de ε `[e_lo, e_hi)`
/// es `ν(M)·w(R)·[Φ(e_hi) − Φ(max(e_lo, z0))]` (la cola de la normal más allá
/// de `z0`, recortada al bin) — bins enteramente bajo `z0` no aportan.
///
/// `epsilon_edges` son los bordes internos de los bines de ε (p. ej.
/// `[-2.0, -1.0, 0.0, 1.0, 2.0]` da 6 bins: `(-∞,-2)`, `[-2,-1)`, ...,
/// `[2,+∞)` — los bordes ±∞ se agregan automáticamente).
///
/// Invariante: `Σ rate` sobre el resultado es exactamente
/// `hazard_curve(gmpe, sources, site, im, &[level], dm)[0]` (mismo cómputo,
/// solo particionado por ε en vez de colapsado).
pub fn disaggregate<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    site: (f64, f64, f64),
    im: Im,
    level: f64,
    epsilon_edges: &[f64],
    dm: f64,
) -> Vec<DisaggBin> {
    let (slon, slat, vs30) = site;
    let ln_y = level.ln();

    let mut edges = Vec::with_capacity(epsilon_edges.len() + 2);
    edges.push(f64::NEG_INFINITY);
    edges.extend_from_slice(epsilon_edges);
    edges.push(f64::INFINITY);

    let mut bins = Vec::new();
    for src in sources {
        for &(m, nu_m) in &src.gr().bin_rates(dm) {
            let dists = src.distance_distribution(slon, slat, m);
            for &(w, r) in &dists {
                let pred = gmpe.predict(im, m, r, vs30);
                let z0 = (ln_y - pred.ln_median) / pred.sigma();
                for pair in edges.windows(2) {
                    let (e_lo, e_hi) = (pair[0], pair[1]);
                    let lo = e_lo.max(z0);
                    if lo >= e_hi {
                        continue;
                    }
                    let p = normal_cdf(e_hi) - normal_cdf(lo);
                    if p <= 0.0 {
                        continue;
                    }
                    // Centro finito del bin — los extremos ±∞ se reportan
                    // como el borde real ± 0.5 (ancho representativo).
                    let center = match (e_lo.is_finite(), e_hi.is_finite()) {
                        (true, true) => 0.5 * (e_lo + e_hi),
                        (false, true) => e_hi - 0.5,
                        (true, false) => e_lo + 0.5,
                        (false, false) => 0.0,
                    };
                    bins.push((m, r, center, w * nu_m * p));
                }
            }
        }
    }

    let total: f64 = bins.iter().map(|b| b.3).sum();
    bins.into_iter()
        .map(|(mag, dist_km, epsilon, rate)| DisaggBin {
            mag,
            dist_km,
            epsilon,
            rate,
            fraction: if total > 0.0 { rate / total } else { 0.0 },
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hazard::hazard_curve;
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
    fn disagg_rate_matches_hazard_curve() {
        let src = demo_source();
        let sources: Vec<&dyn Source> = vec![&src];
        let site = (-71.2, -33.0, 600.0);
        let level = 0.15;
        let edges = [-2.0, -1.0, 0.0, 1.0, 2.0];

        let bins = disaggregate(&GenericAttenuation, &sources, site, Im::Pga, level, &edges, 0.1);
        let total_disagg: f64 = bins.iter().map(|b| b.rate).sum();

        let curve = hazard_curve(&GenericAttenuation, &sources, site, Im::Pga, &[level], 0.1);
        assert!(
            (total_disagg - curve[0]).abs() / curve[0] < 1e-9,
            "disagg={total_disagg} hazard_curve={}",
            curve[0]
        );

        let total_fraction: f64 = bins.iter().map(|b| b.fraction).sum();
        assert!((total_fraction - 1.0).abs() < 1e-9, "fracciones suman {total_fraction}");
    }

    #[test]
    fn disagg_bins_have_positive_epsilon_beyond_z0() {
        // Con un nivel alto (poco probable) domina la cola positiva de ε.
        let src = demo_source();
        let sources: Vec<&dyn Source> = vec![&src];
        let bins = disaggregate(
            &GenericAttenuation, &sources, (-71.2, -33.0, 600.0), Im::Pga, 1.0,
            &[-2.0, -1.0, 0.0, 1.0, 2.0], 0.1,
        );
        assert!(!bins.is_empty());
        let dominant = bins.iter().max_by(|a, b| a.fraction.partial_cmp(&b.fraction).unwrap()).unwrap();
        assert!(dominant.epsilon > 0.0, "el bin dominante debería tener ε>0: {dominant:?}");
    }
}
