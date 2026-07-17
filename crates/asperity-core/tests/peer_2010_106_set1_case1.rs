//! Validación contra PEER Report 2010/106 ("Verification of Probabilistic
//! Seismic Hazard Analysis Computer Programs", Thomas, Wong & Abrahamson,
//! May 2010, PEER Lifelines Program) — Test Case Set 1, Case 1.
//!
//! A diferencia de `validation/` (que compara contra `openquake.hazardlib`
//! corriendo sobre la geometría real de Chile), esto valida el NÚCLEO
//! matemático de `asperity` — la integral de Cornell-McGuire y el cálculo
//! geométrico de distancia — contra un caso con solución analítica
//! EXACTA, publicada por un grupo de trabajo de 10+ códigos PSHA
//! independientes (EZ-FRISK, HAZ38, OpenSHA, FRISK88M, XCD52/HAZ50/TREE50,
//! HazFX, ALEAS, EQ-Elements, GP-Haz, NEWHAZ, faultsource-20 — ninguno es
//! OpenQuake, que ni existía en 2001-2010 cuando se corrió este proyecto).
//! No depende de ningún software específico.
//!
//! PDF descargado de <https://peer.berkeley.edu/sites/default/files/web_peer_10106_patricia_thomas_ivan_wong_norman_abrahamson.pdf>
//! (enlace público en <https://peer.berkeley.edu/publications/2010-106>).
//!
//! **Case 1** (p. 15, Table 3.1 y 3.2): evento de magnitud única (M 6.5,
//! "delta function") que rompe el plano de falla COMPLETO de "Fault 1"
//! (vertical, strike-slip, 25 km — coordenadas reales en el reporte: extremo
//! sur (38.00000°, -122.000°), extremo norte (38.22480°, -122.000°)).  Sin
//! variabilidad en magnitud, distancia NI atenuación (sigma=0): "the
//! resulting hazard curve is a horizontal line at the fault activity rate
//! extending to the ground motion value predicted for the magnitude and
//! distance" (p. 15) — literalmente una función escalón, verificable a
//! mano. El reporte da la tasa de actividad exacta (2.853E-3/año, de
//! slip-rate 2mm/año + área de falla) y, en la Tabla 3.2, la mediana de PGA
//! (Sadigh et al. 1997, roca) YA CALCULADA para cada uno de los 7 sitios.
//!
//! Este test NO reimplementa Sadigh et al. (1997) — no está en `tremor` y
//! hacerlo solo para este caso sería una desviación de alcance. En cambio,
//! usa esas medianas YA PUBLICADAS como entrada de una GMPE de tabla
//! (`sigma=0`), y valida dos cosas que sí son 100% propias de `asperity`:
//! 1. Que `tremor_core::distance::Rupture::rjb` (reusada por `FaultSource`)
//!    da las distancias reales publicadas (0, 10, 50 km) para los 7 sitios,
//!    construyendo la falla desde sus coordenadas reales — no le doy la
//!    distancia, la calculo.
//! 2. Que `hazard::hazard_curve` reproduce la función escalón analítica
//!    exacta (ν si nivel < mediana, 0 si nivel > mediana) en los 18 niveles
//!    de PGA que el reporte especifica (p. 12).

use asperity_core::hazard::hazard_curve;
use asperity_core::scalerel::MagAreaScaling;
use asperity_core::{FaultSource, GutenbergRichter, Source};
use tremor_core::distance::Rupture;
use tremor_core::gmpe::{GmPrediction, Gmpe, Im};
use tremor_core::shakemap::DistanceMetric;

/// Tasa de actividad de falla publicada (p. 15): "the fault activity rate of
/// 2.853E-3 is easily computed using the slip rate (2 mm/year) and fault
/// area (300 km²)".
const RATE_PER_YEAR: f64 = 2.853e-3;

/// GMPE de tabla: devuelve la mediana de PGA YA PUBLICADA en la Tabla 3.2
/// (p. 15) según la distancia, con sigma=0 ("Sigma = 0 for the attenuation
/// relationship implies that the sigma... is artificially set to zero, not
/// that the sigma is truncated", p. 12) — NO reimplementa Sadigh et al.
/// (1997), solo reusa sus 3 valores de mediana ya calculados por el reporte
/// para las 3 distancias reales de este caso (0, 10, 50 km).
struct PeerTable32;

impl Gmpe for PeerTable32 {
    fn name(&self) -> &str {
        "PEER (2010) Table 3.2 (medianas Sadigh et al. 1997, sigma=0)"
    }
    fn predict(&self, _im: Im, _mag: f64, r_km: f64, _vs30: f64) -> GmPrediction {
        // Empareja contra la distancia real más cercana de la tabla (0, 10,
        // 50 km) -- tolerancia generosa porque Rjb calculado por asperity
        // sobre coordenadas reales no da exactamente 0/10/50 al milímetro.
        let median_g: f64 = if r_km < 5.0 {
            0.7717
        } else if r_km < 30.0 {
            0.3123
        } else {
            0.0497
        };
        GmPrediction { ln_median: median_g.ln(), phi: 0.0, tau: 0.0 }
    }
}

/// Construye "Fault 1" (Table 3.1: vertical, strike-slip) desde sus
/// coordenadas REALES publicadas (Appendix A, p. A-3): extremo sur
/// (38.00000, -122.000), extremo norte (38.22480, -122.000) -- un solo
/// segmento recto orientado norte-sur, vertical (dip=90°).
fn fault_1() -> FaultSource {
    const KM_PER_DEG_LAT: f64 = 111.32;
    let south_lat = 38.00000_f64;
    let north_lat = 38.22480_f64;
    let lon = -122.000_f64;
    let length_km = (north_lat - south_lat) * KM_PER_DEG_LAT;
    let top_center_lat = 0.5 * (south_lat + north_lat);
    // Log(W) = 0.5*M - 2.15 (Table 3.1, relación de dimensión de ruptura;
    // sigma=0 para esta relación en Case 1) a M=6.5.
    let width_km = 10f64.powf(0.5 * 6.5 - 2.15);
    // Log(A) = M - 4 (Table 3.1, área de PEER -- DISTINTA de Wells &
    // Coppersmith): a M=6.5 da ~316.2 km², que excede levemente el área del
    // plano real (largo x ancho arriba, ~315.1 km²) y por lo tanto satura
    // exactamente al plano completo -- "ruptures the entire fault plane"
    // (p. 15), sin flotar, como pide el caso.
    let peer_area_km2 = 10f64.powf(6.5 - 4.0);

    FaultSource {
        rupture: Rupture {
            top_center_lon: lon,
            top_center_lat,
            strike_deg: 0.0, // corre norte-sur
            dip_deg: 90.0,   // vertical
            length_km,
            width_km,
            ztor_km: 0.0, // aflora en superficie
        },
        gr: GutenbergRichter { a: RATE_PER_YEAR.log10() + 0.9 * 6.5, b: 0.9, m_min: 6.5, m_max: 6.5 },
        metric: DistanceMetric::Rjb,
        msr: MagAreaScaling::Fixed { area_km2: peer_area_km2 },
        rupture_aspect_ratio: length_km / width_km,
    }
}

/// Los 7 sitios reales (Appendix A, p. A-3) con su distancia esperada
/// (Table 3.2, p. 15) y mediana de PGA publicada.
const SITES: [(&str, f64, f64, f64, f64); 7] = [
    // (comentario, lat, lon, Rjb_esperado_km, mediana_PGA_g)
    ("On Fault Midpoint along Strike", 38.113, -122.000, 0.0, 0.7717),
    ("10km West of fault, at midpoint", 38.113, -122.114, 10.0, 0.3123),
    ("50km West of fault, at midpoint", 38.111, -122.570, 50.0, 0.0497),
    ("South end of fault", 38.000, -122.000, 0.0, 0.7717),
    ("10km south of fault along strike", 37.910, -122.000, 10.0, 0.3123),
    ("North end of fault", 38.225, -122.000, 0.0, 0.7717),
    ("10km East of fault, at midpoint", 38.113, -121.886, 10.0, 0.3123),
];

/// Los 18 niveles de PGA que el reporte pide explícitamente (p. 12).
const LEVELS: [f64; 18] = [
    0.001, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0,
];

#[test]
fn rjb_matches_published_distances() {
    let fault = fault_1();
    for &(label, lat, lon, expected_km, _median) in &SITES {
        let d = fault.distance_distribution(lon, lat, 6.5);
        assert_eq!(d.len(), 1, "{label}: magnitud delta no deberia flotar (area no excede el plano)");
        let (w, r) = d[0];
        assert!((w - 1.0).abs() < 1e-9, "{label}: peso deberia ser 1.0, fue {w}");
        assert!(
            (r - expected_km).abs() < 1.5,
            "{label}: Rjb calculado={r:.2} km, esperado={expected_km} km (PEER 2010/106 Table 3.2)"
        );
    }
}

#[test]
fn hazard_curve_matches_analytical_step_function() {
    let fault = fault_1();
    let sources: Vec<&dyn Source> = vec![&fault];
    let site_pga = std::f64::consts::PI; // vs30 irrelevante (GMPE de tabla lo ignora)

    for &(label, lat, lon, _expected_km, median) in &SITES {
        let curve = hazard_curve(&PeerTable32, &sources, (lon, lat, site_pga), Im::Pga, &LEVELS, 0.1);
        for (&level, &rate) in LEVELS.iter().zip(&curve) {
            if level < median {
                assert!(
                    (rate - RATE_PER_YEAR).abs() / RATE_PER_YEAR < 1e-6,
                    "{label} @ {level}g: tasa={rate:e}, esperada={RATE_PER_YEAR:e} (nivel < mediana {median}g)"
                );
            } else {
                assert!(
                    rate < RATE_PER_YEAR * 1e-6,
                    "{label} @ {level}g: tasa={rate:e}, esperada ~0 (nivel > mediana {median}g)"
                );
            }
        }
    }
}
