//! Recurrencia de Gutenberg-Richter (doblemente truncada).
//!
//! En uso real, `a` y `b` provienen de `omori` (b-value del catálogo).

/// GR doblemente truncada en [m_min, m_max], de log10 N(≥M) = a − b·M.
#[derive(Debug, Clone, Copy)]
pub struct GutenbergRichter {
    pub a: f64,
    pub b: f64,
    pub m_min: f64,
    pub m_max: f64,
}

impl GutenbergRichter {
    /// Ajusta `b` (Tinti & Mulargia 1987, vía `omori::gr::b_value_tinti_mulargia`)
    /// y `a` (`omori::gr::a_value`) desde un catálogo real, cerrando la cadena
    /// omori → asperity. `mc`: magnitud de completitud; `dm`: ancho de bin del
    /// catálogo (0.1 típico; `0.0` con magnitudes continuas usa Aki-Utsu en
    /// vez de Tinti-Mulargia, que exige `dm > 0`). `m_max`: magnitud máxima
    /// creíble para la fuente (no viene del catálogo — es un juicio experto
    /// aparte, típicamente de la falla/zona completa).
    ///
    /// `None` si el catálogo no tiene eventos sobre el corte de completitud
    /// (mismos casos que degeneran el ajuste de `omori::gr`).
    pub fn from_catalog(
        cat: &omori_core::catalog::Catalog,
        mc: f64,
        dm: f64,
        m_max: f64,
    ) -> Option<Self> {
        let b = if dm > 0.0 {
            omori_core::gr::b_value_tinti_mulargia(cat, mc, dm)?
        } else {
            omori_core::gr::b_value_aki_utsu(cat, mc, dm)?
        };
        let a = omori_core::gr::a_value(cat, b, mc, dm);
        Some(Self { a, b, m_min: mc, m_max })
    }

    /// Tasa total de eventos con M ≥ m_min (ν).
    pub fn total_rate(&self) -> f64 {
        10f64.powf(self.a - self.b * self.m_min)
    }

    /// Discretiza [m_min, m_max] en bins de ancho `dm`; devuelve (M_centro, tasa_bin).
    /// La suma de tasas ≈ `total_rate` (distribución exponencial truncada).
    ///
    /// Caso degenerado `m_max <= m_min` (evento característico de magnitud
    /// única, un "delta function" en M — p. ej. PEER (2010) Test Set 1 Case 1:
    /// magnitud fija en la ruptura completa de la falla): la fórmula general
    /// da `0/0` (tanto el numerador como `denom` se anulan), así que se
    /// devuelve directamente un único bin con toda `total_rate` en `m_min`.
    pub fn bin_rates(&self, dm: f64) -> Vec<(f64, f64)> {
        let nu = self.total_rate();
        if self.m_max <= self.m_min {
            return vec![(self.m_min, nu)];
        }
        let beta = self.b * std::f64::consts::LN_10;
        let denom = 1.0 - (-beta * (self.m_max - self.m_min)).exp();
        let n = (((self.m_max - self.m_min) / dm).floor() as usize).max(1);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let m_lo = self.m_min + i as f64 * dm;
            let m_hi = (m_lo + dm).min(self.m_max);
            let m_c = 0.5 * (m_lo + m_hi);
            let p = ((-beta * (m_lo - self.m_min)).exp() - (-beta * (m_hi - self.m_min)).exp()) / denom;
            out.push((m_c, nu * p));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bin_rates_delta_function_when_m_max_equals_m_min() {
        // Evento característico de magnitud única (m_max == m_min): un solo
        // bin con toda la tasa, no 0/0 -- ver PEER (2010) Test Set 1 Case 1.
        let gr = GutenbergRichter { a: 4.0, b: 1.0, m_min: 6.5, m_max: 6.5 };
        let bins = gr.bin_rates(0.1);
        assert_eq!(bins.len(), 1);
        assert_eq!(bins[0].0, 6.5);
        assert!((bins[0].1 - gr.total_rate()).abs() < 1e-12);
        assert!(bins[0].1.is_finite());
    }

    #[test]
    fn bin_rates_sum_to_total() {
        let gr = GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 8.0 };
        let total: f64 = gr.bin_rates(0.1).iter().map(|(_, r)| r).sum();
        assert!((total - gr.total_rate()).abs() / gr.total_rate() < 0.02);
    }

    #[test]
    fn from_catalog_recovers_b_and_is_usable() {
        use omori_core::catalog::{Catalog, Event};
        // Catálogo sintético G-R exacto en centros de bin (b=1, mc=3.0),
        // mismo generador que omori::gr::tests::tinti_mulargia_recovers_binned_b.
        let mut ev = Vec::new();
        for i in 0..=30 {
            let m = 3.0 + i as f64 * 0.1;
            let n = (1e6 * 10f64.powf(-m) * (1.0 - 10f64.powf(-0.1))).round() as usize;
            for _ in 0..n {
                ev.push(Event::new(0.0, -71.0, -33.0, 10.0, m));
            }
        }
        let cat = Catalog::new(ev);
        let gr = GutenbergRichter::from_catalog(&cat, 3.0, 0.1, 8.0).unwrap();
        assert!((gr.b - 1.0).abs() < 0.01, "b={}", gr.b);
        assert_eq!(gr.m_min, 3.0);
        assert_eq!(gr.m_max, 8.0);
        assert!(gr.total_rate() > 0.0);
    }

    #[test]
    fn from_catalog_none_on_empty() {
        use omori_core::catalog::Catalog;
        let cat = Catalog::new(Vec::new());
        assert!(GutenbergRichter::from_catalog(&cat, 3.0, 0.1, 8.0).is_none());
    }
}
