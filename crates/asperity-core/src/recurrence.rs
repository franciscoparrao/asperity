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
    /// y `a` ANUALIZADA desde un catálogo real, cerrando la cadena
    /// omori → asperity. `mc`: magnitud de completitud; `dm`: ancho de bin del
    /// catálogo (0.1 típico; `0.0` con magnitudes continuas usa Aki-Utsu en
    /// vez de Tinti-Mulargia, que exige `dm > 0`). `m_max`: magnitud máxima
    /// creíble para la fuente (no viene del catálogo — es un juicio experto
    /// aparte, típicamente de la falla/zona completa). `duration_years`: lapso
    /// del catálogo EN AÑOS.
    ///
    /// ⚠ Dos requisitos que el PSHA impone y que el llamador debe garantizar:
    ///
    /// 1. **Catálogo DECLUSTERIZADO** (solo eventos de fondo / mainshocks): la
    ///    integral de Cornell-McGuire asume ocurrencia de Poisson, que las
    ///    réplicas violan. Declusteriza antes con `omori::decluster`
    ///    (Reasenberg o Gardner-Knopoff) y pasa `output.background()`.
    /// 2. **Tasa ANUAL, no conteo**: `omori::gr::a_value` da la `a` de
    ///    `N(≥M) = 10^(a − bM)` con `N` el CONTEO sobre el lapso del catálogo.
    ///    Acá se anualiza (`a − log10(duration_years)`) para que
    ///    [`total_rate`](Self::total_rate) sea una tasa anual —lo que espera la
    ///    integral de peligro—, no un conteo. omori no puede hacerlo solo: su
    ///    `Event::time` es de unidad definida por el llamador (días típicamente),
    ///    así que el lapso en años lo provee quien llama.
    ///
    /// `None` si el catálogo no tiene eventos sobre el corte de completitud
    /// (mismos casos que degeneran el ajuste de `omori::gr`), o si
    /// `duration_years` no es finito y positivo.
    pub fn from_catalog(
        cat: &omori_core::catalog::Catalog,
        mc: f64,
        dm: f64,
        m_max: f64,
        duration_years: f64,
    ) -> Option<Self> {
        if !duration_years.is_finite() || duration_years <= 0.0 {
            return None;
        }
        let b = if dm > 0.0 {
            omori_core::gr::b_value_tinti_mulargia(cat, mc, dm)?
        } else {
            omori_core::gr::b_value_aki_utsu(cat, mc, dm)?
        };
        // a_value es conteo (log10 N + b·mc); anualizar restando log10(años).
        let a = omori_core::gr::a_value(cat, b, mc, dm) - duration_years.log10();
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
        // 50 años de catálogo: la tasa anual debe ser 1/50 del conteo.
        let gr = GutenbergRichter::from_catalog(&cat, 3.0, 0.1, 8.0, 50.0).unwrap();
        assert!((gr.b - 1.0).abs() < 0.01, "b={}", gr.b);
        assert_eq!(gr.m_min, 3.0);
        assert_eq!(gr.m_max, 8.0);
        assert!(gr.total_rate() > 0.0);
        // total_rate anual = conteo(≥mc) / años. El generador pone
        // N(≥3.0) = 1e6·(1 - 10^-0.1)·Σ10^-m ≈ 1e6·10^-3·... ; en vez de
        // recomputarlo, verifico la relación de anualización: correr con
        // otra duración escala la tasa exactamente por el cociente inverso.
        let gr10 = GutenbergRichter::from_catalog(&cat, 3.0, 0.1, 8.0, 10.0).unwrap();
        assert!((gr10.total_rate() / gr.total_rate() - 5.0).abs() < 1e-9, "anualización mal escalada");
        assert!((gr10.b - gr.b).abs() < 1e-12, "b no debe depender de la duración");
    }

    #[test]
    fn from_catalog_none_on_empty_or_bad_duration() {
        use omori_core::catalog::{Catalog, Event};
        let empty = Catalog::new(Vec::new());
        assert!(GutenbergRichter::from_catalog(&empty, 3.0, 0.1, 8.0, 10.0).is_none());
        // duración no positiva → None (no dividir por cero al anualizar).
        let cat = Catalog::new(vec![Event::new(0.0, -71.0, -33.0, 10.0, 4.0)]);
        assert!(GutenbergRichter::from_catalog(&cat, 3.0, 0.1, 8.0, 0.0).is_none());
    }
}
