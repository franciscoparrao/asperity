//! Validación contra PEER Report 2010/106, Test Case Set 1, **Case 7**
//! (modelo característico de Youngs & Coppersmith 1985).
//!
//! Extiende `peer_2010_106_set1_case5.rs` (G-R exponencial truncado) al
//! modelo de recurrencia "característico": Youngs, R.R. & Coppersmith, K.J.
//! (1985), "Implications of fault slip rates and earthquake recurrence
//! models to probabilistic seismic hazard estimates", Bulletin of the
//! Seismological Society of America, 75(4), 939–964 — ecuaciones (16)/(17),
//! p. 954. El caso (Table 3.1, p. 12): Fault 1 (la misma de Case 1/5),
//! Mchar=6.2, Mmax=6.45, Mmin=5.0, b=0.9, slip rate=2mm/año, Sadigh et al.
//! (1997) roca, sigma=0.
//!
//! **Este modelo de recurrencia NO existe en `asperity_core::recurrence`**
//! (el único que hay es [`asperity_core::GutenbergRichter`], G-R simple —
//! todo lo que el scope V1/v2 real de `asperity` necesita, ver `CLAUDE.md`).
//! Implementarlo como tipo de producción sería alcance no pedido (el
//! objetivo es validar el núcleo de `asperity`, no añadir un modelo de
//! recurrencia que la sub-familia sísmica no usa hoy). Por eso este archivo
//! implementa el modelo Y&C 1985 de forma AUTOCONTENIDA (privada al test),
//! transcrito directamente del código fuente real de
//! `openquake.hazardlib.mfd.youngs_coppersmith_1985.YoungsCoppersmith1985MFD`
//! (no de memoria) y reusa la geometría/GMPE/distancia YA validadas de
//! `asperity_core` (`FaultSource`, `MagAreaScaling::LogLinear`,
//! `Sadigh1997`) para el resto del cálculo.
//!
//! **Verificación de la transcripción:** en vez de derivar la tasa total a
//! mano (como tuve que hacer, con una discrepancia de ~30% sin reconciliar,
//! en `peer_2010_106_set1_case5.rs`), acá corrí la implementación REAL de
//! `YoungsCoppersmith1985MFD.from_total_moment_rate(...)` en el venv local
//! (`oq-venv`) con los parámetros reales de este caso (mismo momento
//! sísmico total que Case 1/5: mu=3e10 Pa, área del plano completo de Fault
//! 1 ≈315.04 km², slip rate=2mm/año) y anclé la transcripción Rust contra
//! esos 5 números exactos (`a_val`, `char_rate`, tasa total, tasa de la
//! parte G-R, tasa de la parte característica) a tolerancia 1e-6 relativa —
//! mismo rigor que la verificación de coeficientes GMPE (`gmpe_parity.rs`),
//! aplicado acá a una fórmula de recurrencia en vez de una ecuación de
//! atenuación. Esto SÍ depende de `openquake.hazardlib` para esta pieza
//! puntual (a diferencia del resto de la validación PEER, que es
//! independiente) — es equivalente en espíritu a usar el código fuente de
//! hazardlib como referencia de transcripción de una fórmula publicada,
//! como ya se hizo para los coeficientes de Sadigh1997 en Case 5, no una
//! comparación de resultado final de peligro contra OpenQuake.
//!
//! **Confirmación independiente:** la tasa total resultante (≈0.01246/año)
//! coincide con el punto inicial (PGA→0) que se lee en las Figuras
//! 3.52–3.54 (Sitios 4/5/6, "Hand Solution") — visiblemente justo por
//! encima de la grilla de 0.01/año, consistente con el número calculado.
//!
//! El resto de la metodología (sigma=0 → función escalón exacta, cota
//! exacta de cola superior por la mediana máxima de Case 1, simetría
//! Sitio4≈Sitio6, Sitio5≤Sitio4/6) es idéntica a Case 5 — ver ese archivo
//! para el razonamiento completo.

use asperity_core::scalerel::MagAreaScaling;
use asperity_core::{FaultSource, GutenbergRichter, Source};
use tremor_core::distance::Rupture;
use tremor_core::gmpe::sadigh1997::Sadigh1997;
use tremor_core::gmpe::{FaultMechanism, GmPrediction, Gmpe, Im};
use tremor_core::shakemap::DistanceMetric;

/// Ancho del "boxcar" característico (Δmc), fijo en 0.5 unidades de
/// magnitud -- Youngs & Coppersmith (1985), p. 954, y
/// `youngs_coppersmith_1985.py::DELTA_CHAR`.
const DELTA_CHAR: f64 = 0.5;

/// Transcripción directa de
/// `openquake.hazardlib.mfd.youngs_coppersmith_1985.YoungsCoppersmith1985MFD`
/// (constructor con `total_moment_rate`, `_get_rate`,
/// `_get_min_mag_and_num_bins`, `get_annual_occurrence_rates` y el ajuste de
/// misfit de `from_total_moment_rate`) -- ver comentario del módulo.
struct YoungsCoppersmith1985 {
    min_mag: f64,
    b_val: f64,
    char_mag: f64,
    bin_width: f64,
    a_val: f64,
    char_rate: f64,
}

impl YoungsCoppersmith1985 {
    /// Resuelve `a_val`/`char_rate` para un momento sísmico total dado
    /// (ecuaciones 16/17, p. 954) -- misma matemática que el bloque
    /// `if total_moment_rate is not None` del constructor de hazardlib.
    fn solve(min_mag: f64, b_val: f64, char_mag: f64, total_moment_rate: f64) -> (f64, f64, f64) {
        let beta = b_val * std::f64::consts::LN_10;
        let mu = char_mag + DELTA_CHAR / 2.0;
        let m0 = min_mag;
        let c = 1.5;
        let d = 9.05;
        let mo_u = 10f64.powf(c * mu + d);
        let c1 = (-beta * (mu - m0 - 0.5)).exp();
        let c2 = (-beta * (mu - m0 - 1.5)).exp();
        let c3 = beta * c2 / (2.0 * (1.0 - c1) + beta * c2);
        let c4 = (b_val * 10f64.powf(-c / 2.0) / (c - b_val))
            + (b_val * beta.exp() * (1.0 - 10f64.powf(-c / 2.0)) / c);
        let n_min_mag = (1.0 - c1) * total_moment_rate / ((1.0 - c3) * c1 * mo_u * c4);
        let char_rate = c3 * n_min_mag;
        let a_val = ((n_min_mag - char_rate)
            / (10f64.powf(-b_val * min_mag) - 10f64.powf(-b_val * (char_mag - 0.25))))
        .log10();
        (a_val, char_rate, n_min_mag)
    }

    /// `YoungsCoppersmith1985MFD.from_total_moment_rate` -- segunda pasada
    /// que corrige el error de discretización del binning antes de fijar la
    /// tasa final (ver comentario del bug tracker en hazardlib:
    /// gem/oq-engine#4930, citado en el docstring de la función original).
    fn from_total_moment_rate(min_mag: f64, b_val: f64, char_mag: f64, total_moment_rate: f64, bin_width: f64) -> Self {
        let (a_val, char_rate, _) = Self::solve(min_mag, b_val, char_mag, total_moment_rate);
        let tmp = Self { min_mag, b_val, char_mag, bin_width, a_val, char_rate };
        let calculated_moment_rate: f64 =
            tmp.annual_occurrence_rates().iter().map(|&(m, r)| r * 10f64.powf(1.5 * m + 9.05)).sum();
        let misfit = calculated_moment_rate / total_moment_rate;
        let adjusted_tmr = total_moment_rate / misfit;
        let (a_val2, char_rate2, _) = Self::solve(min_mag, b_val, char_mag, adjusted_tmr);
        Self { min_mag, b_val, char_mag, bin_width, a_val: a_val2, char_rate: char_rate2 }
    }

    /// `_get_rate`: tasa de un bin centrado en `mag`.
    fn rate_at(&self, mag: f64) -> f64 {
        let mag_lo = mag - self.bin_width / 2.0;
        let mag_hi = mag + self.bin_width / 2.0;
        if mag >= self.min_mag && mag < self.char_mag - DELTA_CHAR / 2.0 {
            10f64.powf(self.a_val - self.b_val * mag_lo) - 10f64.powf(self.a_val - self.b_val * mag_hi)
        } else {
            (self.char_rate / DELTA_CHAR) * self.bin_width
        }
    }

    /// `_get_min_mag_and_num_bins`.
    fn min_mag_and_num_bins(&self) -> (f64, usize) {
        let mut min_mag = (self.min_mag / self.bin_width).round() * self.bin_width;
        let mut max_mag = ((self.char_mag + DELTA_CHAR / 2.0) / self.bin_width).round() * self.bin_width;
        min_mag += self.bin_width / 2.0;
        max_mag -= self.bin_width / 2.0;
        let num_bins = ((max_mag - min_mag) / self.bin_width).round() as usize + 1;
        (min_mag, num_bins)
    }

    /// `get_annual_occurrence_rates`.
    fn annual_occurrence_rates(&self) -> Vec<(f64, f64)> {
        let (mut mag, num_bins) = self.min_mag_and_num_bins();
        let mut out = Vec::with_capacity(num_bins);
        for _ in 0..num_bins {
            out.push((mag, self.rate_at(mag)));
            mag += self.bin_width;
        }
        out
    }
}

/// Momento sísmico total liberado por año por el plano COMPLETO de Fault 1
/// (misma falla de Case 1/5): mu·A·slip_rate, con mu=3×10¹¹ dyne/cm²
/// (=3×10¹⁰ Pa, dado en el reporte, p. 12) y A = largo×ancho del plano
/// completo (idéntico a `fault_1_case5`, ~315.04 km²). Unidades N·m/año
/// (convención de Hanks & Kanamori 1979, `M0=10^(1.5*Mw+9.05)`, la misma
/// que usa `YoungsCoppersmith1985MFD` -- distinta de la convención
/// dyne·cm/`16.05` que usa el resto del reporte, pero consistente: 1 N·m =
/// 1e7 dyne·cm, y 16.05 = 9.05 + 7 exactamente).
fn total_moment_rate_per_year() -> f64 {
    const KM_PER_DEG_LAT: f64 = 111.32;
    let length_km = (38.22480 - 38.00000) * KM_PER_DEG_LAT;
    let width_km = 10f64.powf(0.5 * 6.5 - 2.15);
    let area_m2 = length_km * width_km * 1e6;
    const MU_PA: f64 = 3e10;
    const SLIP_RATE_M_PER_YEAR: f64 = 0.002;
    MU_PA * area_m2 * SLIP_RATE_M_PER_YEAR
}

const BIN_WIDTH: f64 = 0.005;

fn mfd() -> YoungsCoppersmith1985 {
    YoungsCoppersmith1985::from_total_moment_rate(5.0, 0.9, 6.2, total_moment_rate_per_year(), BIN_WIDTH)
}

/// Verifica la transcripción contra `YoungsCoppersmith1985MFD.from_total_moment_rate`
/// real (`openquake.hazardlib`, mismos parámetros, bin_width=0.005) -- ver
/// comentario del módulo. Valores obtenidos corriendo la librería real en
/// `oq-venv`, no de memoria.
#[test]
fn transcription_matches_hazardlib_reference() {
    let m = mfd();
    let rates = m.annual_occurrence_rates();
    let total: f64 = rates.iter().map(|&(_, r)| r).sum();
    let gr_part: f64 = rates.iter().filter(|&&(mag, _)| mag < m.char_mag - DELTA_CHAR / 2.0).map(|&(_, r)| r).sum();
    let char_part: f64 = rates.iter().filter(|&&(mag, _)| mag >= m.char_mag - DELTA_CHAR / 2.0).map(|&(_, r)| r).sum();

    let close = |actual: f64, expected: f64, label: &str| {
        let rel = (actual - expected).abs() / expected;
        assert!(rel < 1e-6, "{label}: actual={actual:e} esperado={expected:e} (rel={rel:e})");
    };
    close(m.a_val, 2.292325504964309, "a_val");
    close(m.char_rate, 0.007124488789543999, "char_rate");
    close(total, 0.012457927551573907, "total_rate");
    close(gr_part, 0.005333438762029949, "gr_part");
    close(char_part, 0.007124488789544009, "char_part");
    assert_eq!(rates.len(), 290, "num_bins");
}

/// Envuelve [`Sadigh1997`] forzando sigma=0 -- idéntico a
/// `peer_2010_106_set1_case5.rs::Sadigh1997ZeroSigma` (el caso especifica
/// "Sadigh et al. (1997), rock, sigma 0", p. 18).
struct Sadigh1997ZeroSigma(Sadigh1997);

impl Gmpe for Sadigh1997ZeroSigma {
    fn name(&self) -> &str {
        "Sadigh et al. 1997 (sigma=0, PEER Case 7)"
    }
    fn supports(&self, im: Im) -> bool {
        self.0.supports(im)
    }
    fn predict(&self, im: Im, mag: f64, r_km: f64, vs30: f64) -> GmPrediction {
        let p = self.0.predict(im, mag, r_km, vs30);
        GmPrediction { ln_median: p.ln_median, phi: 0.0, tau: 0.0 }
    }
}

/// "Fault 1" -- misma geometría real que `peer_2010_106_set1_case5.rs::fault_1_case5`.
/// El campo `gr` (G-R simple) NO se usa: la recurrencia real de este caso es
/// [`YoungsCoppersmith1985`] (arriba), calculada aparte y sumada a mano (ver
/// `curve_at`) porque `Source`/`hazard_curve` están acoplados a
/// [`GutenbergRichter`] -- introducir un trait de recurrencia genérico solo
/// para este test sería una abstracción no justificada por el resto del
/// proyecto (que solo usa G-R real, ver `CLAUDE.md`).
fn fault_1_case7() -> FaultSource {
    const KM_PER_DEG_LAT: f64 = 111.32;
    let south_lat = 38.00000_f64;
    let north_lat = 38.22480_f64;
    let lon = -122.000_f64;
    let length_km = (north_lat - south_lat) * KM_PER_DEG_LAT;
    let top_center_lat = 0.5 * (south_lat + north_lat);
    let width_km = 10f64.powf(0.5 * 6.5 - 2.15);

    FaultSource {
        rupture: Rupture {
            top_center_lon: lon,
            top_center_lat,
            strike_deg: 0.0,
            dip_deg: 90.0,
            length_km,
            width_km,
            ztor_km: 0.0,
        },
        gr: GutenbergRichter { a: 0.0, b: 0.9, m_min: 5.0, m_max: 6.45 }, // no usado, ver doc de arriba
        metric: DistanceMetric::Rrup,
        msr: MagAreaScaling::LogLinear { a: -4.0, b: 1.0 }, // Log(A) = M - 4 (Table 3.1)
        rupture_aspect_ratio: 2.0,                          // "Aspect Ratio = 2" (p. 12)
    }
}

const LEVELS: [f64; 18] = [
    0.001, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0,
];

const SITE_4_SOUTH_END: (f64, f64) = (-122.000, 38.000);
const SITE_5_10KM_SOUTH: (f64, f64) = (-122.000, 37.910);
const SITE_6_NORTH_END: (f64, f64) = (-122.000, 38.225);

const MAX_MEDIAN_SITE_4_6: f64 = 0.7717;
const MAX_MEDIAN_SITE_5: f64 = 0.3123;

/// Integral de Cornell-McGuire calculada a mano (mismo cómputo que
/// `asperity_core::hazard::hazard_curve`, pero sumando sobre los bins de
/// [`YoungsCoppersmith1985`] en vez de `GutenbergRichter::bin_rates` -- ver
/// doc de `fault_1_case7`). Con sigma=0, `normal_cdf(±∞)` colapsa a 0/1
/// exactamente igual que en Case 5.
type MagBin = (f64, f64, Vec<(f64, f64)>);

fn curve_at(site: (f64, f64)) -> Vec<f64> {
    let fault = fault_1_case7();
    let gmpe = Sadigh1997ZeroSigma(Sadigh1997 { mech: FaultMechanism::StrikeSlip });
    let (lon, lat) = site;
    let bins = mfd().annual_occurrence_rates();
    let per_bin: Vec<MagBin> =
        bins.iter().map(|&(m, rate)| (m, rate, fault.distance_distribution(lon, lat, m))).collect();

    LEVELS
        .iter()
        .map(|&y| {
            let ln_y = y.ln();
            per_bin
                .iter()
                .map(|(m, rate, dists)| {
                    dists
                        .iter()
                        .map(|&(w, r)| {
                            let pred = gmpe.predict(Im::Pga, *m, r, 760.0);
                            let z = (ln_y - pred.ln_median) / pred.sigma();
                            let exceeds = if z.is_nan() { 0.0 } else { 1.0 - asperity_core::stats::normal_cdf(z) };
                            w * rate * exceeds
                        })
                        .sum::<f64>()
                })
                .sum()
        })
        .collect()
}

#[test]
fn hazard_curve_monotonically_decreasing() {
    for (label, site) in
        [("Site 4", SITE_4_SOUTH_END), ("Site 5", SITE_5_10KM_SOUTH), ("Site 6", SITE_6_NORTH_END)]
    {
        let curve = curve_at(site);
        for w in curve.windows(2) {
            assert!(w[0] >= w[1] - 1e-12, "{label}: curva no monotona: {curve:?}");
        }
    }
}

#[test]
fn site_4_and_site_6_are_approximately_symmetric() {
    let c4 = curve_at(SITE_4_SOUTH_END);
    let c6 = curve_at(SITE_6_NORTH_END);
    for (i, (&r4, &r6)) in c4.iter().zip(&c6).enumerate() {
        if r4 < 1e-8 && r6 < 1e-8 {
            continue;
        }
        let rel = (r4 - r6).abs() / r4.max(r6);
        assert!(rel < 0.03, "nivel {}g: site4={r4:e} site6={r6:e} (rel={rel:.4})", LEVELS[i]);
    }
}

#[test]
fn farther_site_has_lower_or_equal_hazard() {
    let c4 = curve_at(SITE_4_SOUTH_END);
    let c5 = curve_at(SITE_5_10KM_SOUTH);
    for (i, (&r4, &r5)) in c4.iter().zip(&c5).enumerate() {
        assert!(r5 <= r4 + 1e-9, "nivel {}g: site5={r5:e} deberia ser <= site4={r4:e}", LEVELS[i]);
    }
}

/// Tasa a PGA=0.001g debe recuperar la tasa total del MFD (ver
/// `transcription_matches_hazardlib_reference`) -- confirmado además
/// visualmente: las Figuras 3.52-3.54 muestran el punto inicial justo por
/// encima de la grilla de 0.01/año, consistente con ≈0.01246/año.
#[test]
fn lowest_level_recovers_total_rate() {
    let total_rate: f64 = mfd().annual_occurrence_rates().iter().map(|&(_, r)| r).sum();
    for (label, site) in
        [("Site 4", SITE_4_SOUTH_END), ("Site 5", SITE_5_10KM_SOUTH), ("Site 6", SITE_6_NORTH_END)]
    {
        let curve = curve_at(site);
        let rate = curve[0];
        let rel = (rate - total_rate).abs() / total_rate;
        assert!(rel < 0.01, "{label} @ 0.001g: tasa={rate:e}, esperada~{total_rate:e} (rel={rel:.4})");
    }
}

/// Chequeo EXACTO (no lectura de gráfico): igual que Case 5, ninguna
/// combinación (M,R) de esta fuente puede superar la mediana máxima
/// conocida de Case 1 (Table 3.2) -- M=6.5 a distancia mínima. Nota:
/// Mmax de este caso es 6.45 (no 6.5), así que la mediana máxima REAL de
/// Case 7 es aún más baja que 0.7717/0.3123g; se usa igualmente esa cota
/// (más floja) porque sigue siendo válida y no depende de recalcular la
/// mediana a M=6.45.
#[test]
fn rate_is_exactly_zero_above_case1_maximum_possible_median() {
    let c4 = curve_at(SITE_4_SOUTH_END);
    let c5 = curve_at(SITE_5_10KM_SOUTH);
    let c6 = curve_at(SITE_6_NORTH_END);
    for (i, &level) in LEVELS.iter().enumerate() {
        if level >= MAX_MEDIAN_SITE_4_6 {
            assert_eq!(c4[i], 0.0, "Site 4 @ {level}g: tasa deberia ser 0, fue {}", c4[i]);
            assert_eq!(c6[i], 0.0, "Site 6 @ {level}g: tasa deberia ser 0, fue {}", c6[i]);
        }
        if level >= MAX_MEDIAN_SITE_5 {
            assert_eq!(c5[i], 0.0, "Site 5 @ {level}g: tasa deberia ser 0, fue {}", c5[i]);
        }
    }
}

/// Orden de magnitud (amplia, documentada) contra el último punto visible
/// de las Figuras 3.52/3.54 (Site 4/6, justo antes de 0.8g) y 3.53 (Site 5,
/// justo antes de 0.3g) -- mismo patrón que Case 5.
#[test]
fn high_pga_tail_matches_hand_solution_order_of_magnitude() {
    let c4 = curve_at(SITE_4_SOUTH_END);
    let c6 = curve_at(SITE_6_NORTH_END);
    let c5 = curve_at(SITE_5_10KM_SOUTH);
    let idx_07 = LEVELS.iter().position(|&l| l == 0.7).unwrap();
    let idx_03 = LEVELS.iter().position(|&l| l == 0.3).unwrap();

    for (label, rate) in [("Site 4 @ 0.7g", c4[idx_07]), ("Site 6 @ 0.7g", c6[idx_07])] {
        assert!((5e-5..5e-4).contains(&rate), "{label}: tasa={rate:e}, esperada en [5e-5, 5e-4) (Fig. 3.52/3.54)");
    }
    // Site 5: la curva cae abruptamente entre 0.25g (~1.5-2e-3, visible en
    // Fig. 3.53) y ~0.27g, quedando fuera del rango visible del grafico
    // (por debajo de la grilla de 0.0001/anio) ya en 0.3g -- se compara acá
    // en 0.3g, no en 0.25g (que todavia esta en la parte empinada de la
    // caida, mas dificil de acotar con una banda amplia).
    let site5_rate = c5[idx_03];
    assert!(
        (1e-6..2e-4).contains(&site5_rate),
        "Site 5 @ 0.3g: tasa={site5_rate:e}, esperada en [1e-6, 2e-4) (Fig. 3.53, tras la caida abrupta)"
    );
}
