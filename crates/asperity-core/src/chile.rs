//! Zonacion sismica real de Chile -- modelo SARA (South America Risk
//! Assessment), GEM Foundation, v1.0 (050516), licencia CC BY-SA 4.0.
//!
//! Fuente primaria: `ssm.xml` (modelo de fuentes OpenQuake NRML 0.5),
//! descargado de <https://cloud.openquake.org/s/7wLCfkreGG3pCXT>, documentado
//! en el reporte tecnico GEM "PSHA input model documentation for South
//! America" (<https://hazard.openquake.org/gem/pdf/sam-report.pdf>).
//! Transcrito y agregado 2026-07-16 -- metodologia de extraccion por
//! categoria:
//!
//! - **Cortical** ([`crustal_faults`]): 113 [`FaultSource`], una por cada
//!   falla activa `CL-*` (`simpleFaultSource`, tectonicRegion "Active Shallow
//!   Crust") de `ssm.xml`. Geometria real: rumbo = azimut de la traza
//!   digitalizada (primer -> ultimo vertice; la convencion OpenQuake define el
//!   manteo hacia rumbo+90 grados, igual que [`tremor_core::distance::Rupture`],
//!   por eso no hace falta corregir segun direccion de manteo); `top_center` =
//!   centroide de la traza; ancho = (lsd - usd) / sin(dip). El XML da tasas
//!   incrementales (`incrementalMFD`) por bin de 0.1, no a/b directo: `b` se
//!   ajusto por regresion log-lineal de la tasa incremental vs M, y `a` se
//!   ancla EXACTO a la tasa total real (suma de tasas = 10^(a - b*m_min), sin
//!   aproximacion). GMPE: BSSA14, distancia Rjb, **mecanismo real por falla**
//!   ([`crustal_mechanisms`], clasificado desde el `rake` de `ssm.xml` con la
//!   convencion de `boore_2014.py`: strike-slip/reverse/normal) — no
//!   `Unspecified` uniforme; [`chile_hazard_curve`] agrupa las 113 fallas en
//!   3 llamadas (una por mecanismo) y suma. Validado contra hazardlib: usar
//!   `Unspecified` para las 113 sobreestimaba el peligro cortical hasta ~4x
//!   en niveles altos de PGA (ver `validation/`).
//!
//! - **Interfase** ([`interface_zones`]): 4 [`AreaSource`], una por segmento
//!   real i03-i06 ("Interface Segment 1-4", `complexFaultSource`,
//!   tectonicRegion "Subduction Interface") de `ssm.xml` -- Segmento 1 Sur
//!   (Valdivia/Maule, Mw hasta 9.6), 2 Centro (Valparaiso/Coquimbo), 3 Norte
//!   (Atacama), 4 Extremo Norte (Arica/Iquique). Poligono = proyeccion en
//!   superficie del borde superior + borde inferior invertido (cierra el loop)
//!   de la geometria de falla compleja real (`faultTopEdge`/`faultBottomEdge`);
//!   profundidad = promedio de los vertices de ambos bordes. G-R (a, b, mmin,
//!   mmax) tal cual `truncGutenbergRichterMFD` del XML, sin ajuste. GMPE:
//!   `Montalva17::interface()`, distancia Rrup (aproximada por la distancia
//!   hipocentral de [`AreaSource`], igual que toda fuente puntual/areal en v1).
//!
//! - **Intraslab** ([`intraslab_zones`]): 20 [`AreaSource`] (4 zonas x 5
//!   bandas de profundidad real), agregando los `pointSource` intraslab
//!   (grilla de Sudamerica, 61 435 puntos con tectonicRegion "Subduction
//!   IntraSlab") que caen dentro de Chile (lon [-76,-66]: 25 284 puntos) en
//!   las mismas 4 bandas de latitud que los segmentos de interfase. La
//!   profundidad hipocentral real esta fuertemente correlacionada con la
//!   posicion (correlacion profundidad-longitud 0.65-0.90, medida en los
//!   ~25000 puntos reales: sigue el buzamiento de la placa) -- agregar TODO
//!   en una sola profundidad promedio por zona perdia esa estructura y
//!   subestimaba el peligro (validado contra OpenQuake: ratio 1.44x-4.06x,
//!   creciente con el nivel -- ver `validation/README.md`). Por eso cada zona
//!   se subdivide en 5 bandas de profundidad real (ordenando los puntos por
//!   profundidad y partiendo en 5 grupos de igual conteo): por banda,
//!   poligono = bounding box real de SUS puntos (no el de toda la zona);
//!   profundidad = profundidad hipocentral media real de esos puntos; b
//!   ajustado por regresion log-lineal de la SUMA de tasas incrementales de
//!   esos puntos (perfectamente log-lineal: las celdas comparten un b
//!   regional), a anclado exacto a la tasa total real. GMPE:
//!   `Montalva17::intraslab(depth_km)` -- una instancia por sub-zona con su
//!   propia profundidad real -- distancia Rhypo (aprox. por [`AreaSource`],
//!   idem; sin escalamiento M->area, ver `AreaSource::with_scaling`: Rhypo es
//!   distancia al hipocentro, un punto, y no se beneficia de eso).
//!
//! Discrepancia documentada (no oculta): el reporte tecnico GEM (Tabla 3) da
//! a/b de interfase distintos a los del XML final (ej. Segmento 1: reporte
//! a=4.26/b=0.83 vs XML a=5.42/b=0.997) -- posiblemente la tabla es el ajuste a
//! sismicidad observada y el XML el MFD hibrido final (GR + caracteristico).
//! Este modulo usa el XML como fuente autoritativa: es lo que realmente
//! alimenta el modelo de peligro GEM/OpenQuake.
//!
//! Pendiente (no incluido aqui): reconciliar contra SERNAGEOMIN/CSN (sin
//! dataset geometrico descargable encontrado al 2026-07-16) y contra Poulos,
//! Monsalve, Zamora & de la Llera (2019, BSSA) -- verificado solo por
//! abstract, no por texto completo, no se transcriben sus numeros aqui.

use crate::hazard;
use crate::recurrence::GutenbergRichter;
use crate::scalerel::{wc1994_mechanism_from_rake, MagAreaScaling};
use crate::source::{AreaScaling, AreaSource, FaultSource, Source};
use tremor_core::distance::Rupture;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::{FaultMechanism, Im};
use tremor_core::shakemap::DistanceMetric;

/// Espaciamiento de grilla (km) para discretizar las zonas areales
/// (interfase/intraslab) -- ver [`crate::source::AreaSource`].
const ZONE_GRID_KM: f64 = 25.0;

struct CrustalFaultData {
    id: &'static str,
    name: &'static str,
    top_center_lon: f64,
    top_center_lat: f64,
    strike_deg: f64,
    dip_deg: f64,
    length_km: f64,
    width_km: f64,
    ztor_km: f64,
    m_min: f64,
    m_max: f64,
    a: f64,
    b: f64,
    /// Rake real (grados) de `ssm.xml`, sin clasificar -- BSSA14
    /// ([`crustal_mechanisms`], convención `boore_2014.py`: rumbo si
    /// \|rake\|<=30 o >=150) y WC1994 ([`crate::scalerel::wc1994_mechanism_from_rake`],
    /// convención propia: rumbo si \|rake\|<=45 o >=135) clasifican el MISMO
    /// rake con umbrales DISTINTOS -- 49/113 fallas caen justo en el rango
    /// donde ambas difieren, así que no se puede precomputar un solo
    /// `mechanism` y reusarlo para las dos.
    rake_deg: f64,
}

/// 113 fallas corticales activas de Chile (`CL-*`, `simpleFaultSource`
/// de `ssm.xml`, GEM SARA v1.0). Ver metodologia de rumbo/ancho/G-R en el
/// docstring del modulo.
const CRUSTAL_FAULTS: [CrustalFaultData; 113] = [
    CrustalFaultData { id: "CL-001a", name: "San Ramon 01a", top_center_lon: -70.5313, top_center_lat: -33.4757, strike_deg: 357.52, dip_deg: 37.0, length_km: 28.22, width_km: 33.23, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.5048, b: 0.8654, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-002b", name: "Falla Topocalma 002b", top_center_lon: -71.809, top_center_lat: -34.2226, strike_deg: 142.46, dip_deg: 72.0, length_km: 34.57, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5984, b: 0.8654, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-002c", name: "Falla Topocalma 002c", top_center_lon: -71.7632, top_center_lat: -34.3012, strike_deg: 315.58, dip_deg: 72.0, length_km: 42.25, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.6247, b: 0.8654, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-003", name: "Falla Pichilemu", top_center_lon: -71.847, top_center_lat: -34.4975, strike_deg: 135.68, dip_deg: 72.0, length_km: 34.44, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5984, b: 0.8654, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-004b", name: "Falla Lanalhue 004b", top_center_lon: -72.8318, top_center_lat: -38.4495, strike_deg: 324.91, dip_deg: 72.0, length_km: 126.42, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.55, a: 2.7309, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-005", name: "Falla Callaqui", top_center_lon: -71.3282, top_center_lat: -37.8887, strike_deg: 66.89, dip_deg: 87.0, length_km: 42.64, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.6193, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006a", name: "Falla Malalcahuello 006a", top_center_lon: -71.6081, top_center_lat: -38.1057, strike_deg: 13.05, dip_deg: 87.0, length_km: 30.88, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 3.3238, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006aa", name: "Falla Maihue-Anticura 006aa", top_center_lon: -72.0369, top_center_lat: -40.4284, strike_deg: 6.74, dip_deg: 87.0, length_km: 13.49, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2284, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006aaa", name: "Falla Wager 006aaa", top_center_lon: -75.0429, top_center_lat: -47.8394, strike_deg: 63.48, dip_deg: 87.0, length_km: 37.64, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 3.3491, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006b", name: "Falla Malalcahuello 006b", top_center_lon: -71.6344, top_center_lat: -38.7244, strike_deg: 356.76, dip_deg: 87.0, length_km: 66.77, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 3.4118, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006bbb", name: "Falla Rio Cuervo 006bbb", top_center_lon: -72.9772, top_center_lat: -45.111, strike_deg: 17.51, dip_deg: 87.0, length_km: 12.97, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2528, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006dd", name: "Falla Anticura-Todos los Santos 006dd", top_center_lon: -72.2756, top_center_lat: -41.2554, strike_deg: 2.87, dip_deg: 87.0, length_km: 34.82, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 3.3284, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006ddd", name: "Falla Rio Cuervo 006ddd", top_center_lon: -73.0217, top_center_lat: -45.3808, strike_deg: 10.6, dip_deg: 87.0, length_km: 80.74, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 3.4378, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006e", name: "Falla Ralco 006e", top_center_lon: -71.2855, top_center_lat: -37.9635, strike_deg: 13.44, dip_deg: 87.0, length_km: 18.18, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 3.25, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006eee", name: "Falla Punta Colas 006eee", top_center_lon: -73.0066, top_center_lat: -45.3637, strike_deg: 7.05, dip_deg: 87.0, length_km: 30.45, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 3.3238, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006f", name: "Falla Lomin 006f", top_center_lon: -71.2117, top_center_lat: -37.9494, strike_deg: 47.8, dip_deg: 87.0, length_km: 23.6, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 3.3007, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006ff", name: "Falla Peulla-Cochamo 006ff", top_center_lon: -72.1199, top_center_lat: -41.1934, strike_deg: 24.77, dip_deg: 87.0, length_km: 65.66, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.6336, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006gb", name: "Falla Lolco 006b", top_center_lon: -71.4543, top_center_lat: -38.1941, strike_deg: 216.91, dip_deg: 72.0, length_km: 47.56, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 3.4236, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006gc", name: "Falla Lolco 006c", top_center_lon: -71.5012, top_center_lat: -38.3267, strike_deg: 213.67, dip_deg: 72.0, length_km: 36.6, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 3.3787, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006iii", name: "Falla Punta Mano-Lago Yulton 006iii", top_center_lon: -72.9061, top_center_lat: -45.3376, strike_deg: 2.61, dip_deg: 87.0, length_km: 67.25, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 3.4145, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006j", name: "Falla Troyo 006j", top_center_lon: -71.3387, top_center_lat: -38.1363, strike_deg: 9.65, dip_deg: 87.0, length_km: 13.11, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2284, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006jj", name: "Falla Cascajal 006jj", top_center_lon: -72.5132, top_center_lat: -41.9898, strike_deg: 18.03, dip_deg: 87.0, length_km: 32.24, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 3.3259, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006k", name: "Falla Troyo 006k", top_center_lon: -71.3276, top_center_lat: -38.1832, strike_deg: 14.09, dip_deg: 87.0, length_km: 11.28, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2528, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006kk", name: "Falla Comau 006kk", top_center_lon: -72.3915, top_center_lat: -41.9277, strike_deg: 6.45, dip_deg: 87.0, length_km: 118.16, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.55, a: 3.4905, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006kkk", name: "Falla Rio Blanco 006kkk", top_center_lon: -72.718, top_center_lat: -45.2388, strike_deg: 359.1, dip_deg: 87.0, length_km: 54.84, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 3.385, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006m", name: "Falla Troyo 006m", top_center_lon: -71.3299, top_center_lat: -38.3193, strike_deg: 13.07, dip_deg: 87.0, length_km: 28.43, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 3.3024, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006mm", name: "Falla Palena 006mm", top_center_lon: -72.4155, top_center_lat: -43.205, strike_deg: 354.01, dip_deg: 87.0, length_km: 112.96, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.45, a: 3.4796, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006mmm", name: "Falla Los Palos 006mmm", top_center_lon: -72.7599, top_center_lat: -45.2093, strike_deg: 1.08, dip_deg: 87.0, length_km: 34.81, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 3.3284, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006n", name: "Falla Troyo 006n", top_center_lon: -71.4013, top_center_lat: -38.7196, strike_deg: 8.73, dip_deg: 87.0, length_km: 38.26, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 3.3491, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006o", name: "Falla Caburgua 006o", top_center_lon: -71.8283, top_center_lat: -39.1852, strike_deg: 25.79, dip_deg: 87.0, length_km: 20.33, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.75, a: 3.2783, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006oo", name: "Falla Puerto Cisnes 006oo", top_center_lon: -72.5042, top_center_lat: -44.196, strike_deg: 14.26, dip_deg: 87.0, length_km: 116.31, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.55, a: 3.4886, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006p", name: "Falla Caburgua 006p", top_center_lon: -71.7741, top_center_lat: -39.1982, strike_deg: 11.8, dip_deg: 87.0, length_km: 23.75, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 3.3007, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006pp", name: "Falla Fiordo Puyuhuapi 006pp", top_center_lon: -72.9753, top_center_lat: -44.861, strike_deg: 57.19, dip_deg: 87.0, length_km: 43.99, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.6219, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006q", name: "Falla Caburgua 006q", top_center_lon: -71.7819, top_center_lat: -39.4035, strike_deg: 1.06, dip_deg: 87.0, length_km: 14.18, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2284, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006qq", name: "Falla Fiordo Aysen-Puerto Cisnes 006qq", top_center_lon: -73.0218, top_center_lat: -45.0647, strike_deg: 41.28, dip_deg: 87.0, length_km: 96.36, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 2.7157, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006r", name: "Falla Reigolil 006r", top_center_lon: -71.6173, top_center_lat: -39.6835, strike_deg: 12.5, dip_deg: 87.0, length_km: 69.62, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 3.4172, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006rr", name: "Falla Quitralco 006rr", top_center_lon: -73.3215, top_center_lat: -45.6483, strike_deg: 36.55, dip_deg: 87.0, length_km: 65.14, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.6728, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006t", name: "Falla Liquiñe 006t", top_center_lon: -71.8281, top_center_lat: -39.6272, strike_deg: 23.03, dip_deg: 87.0, length_km: 14.28, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2284, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006tt", name: "Falla Riesco-Mañihuales 006tt", top_center_lon: -72.9753, top_center_lat: -45.7102, strike_deg: 49.82, dip_deg: 87.0, length_km: 65.84, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.6728, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006u", name: "Falla Neltume 006u", top_center_lon: -71.9525, top_center_lat: -39.7603, strike_deg: 21.96, dip_deg: 87.0, length_km: 11.05, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 3.2528, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006uu", name: "Falla Estero Francisco 006uu", top_center_lon: -73.5105, top_center_lat: -46.1473, strike_deg: 28.33, dip_deg: 87.0, length_km: 61.57, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.6579, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006vv", name: "Falla Teresa 006vv", top_center_lon: -73.6148, top_center_lat: -46.5079, strike_deg: 33.11, dip_deg: 87.0, length_km: 91.78, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 2.7114, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-006w", name: "Falla Pirihueico-Maihue 006w", top_center_lon: -71.8855, top_center_lat: -39.983, strike_deg: 14.39, dip_deg: 87.0, length_km: 69.2, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 3.4171, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006ww", name: "Falla Canal Costa 006ww", top_center_lon: -73.4976, top_center_lat: -45.4577, strike_deg: 7.64, dip_deg: 87.0, length_km: 74.37, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 3.4302, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006x", name: "Falla Neltume 006x", top_center_lon: -72.0752, top_center_lat: -40.0473, strike_deg: 25.37, dip_deg: 87.0, length_km: 9.98, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.45, a: 3.2375, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006xx", name: "Falla Seno Elefante 006xx", top_center_lon: -73.6297, top_center_lat: -46.147, strike_deg: 8.89, dip_deg: 87.0, length_km: 47.87, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 3.3761, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006y", name: "Falla Liquiñe 006y", top_center_lon: -71.989, top_center_lat: -40.1141, strike_deg: 9.28, dip_deg: 87.0, length_km: 9.42, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.45, a: 3.2375, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006yy", name: "Falla San Rafael 006yy", top_center_lon: -73.8547, top_center_lat: -46.6769, strike_deg: 18.04, dip_deg: 87.0, length_km: 64.0, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 3.409, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006z", name: "Falla Maihue-Anticura 006z", top_center_lon: -72.1318, top_center_lat: -40.6713, strike_deg: 6.91, dip_deg: 87.0, length_km: 85.4, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 3.4451, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-006zz", name: "Falla Golfo de Penas 006zz", top_center_lon: -74.3927, top_center_lat: -47.3865, strike_deg: 33.4, dip_deg: 87.0, length_km: 92.3, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.45, a: 3.4584, b: 0.8654, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-007", name: "Falla Cahquilvin", top_center_lon: -71.2743, top_center_lat: -38.0611, strike_deg: 241.09, dip_deg: 87.0, length_km: 28.11, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.5717, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-008", name: "Falla Ranquil", top_center_lon: -71.2388, top_center_lat: -38.263, strike_deg: 48.39, dip_deg: 72.0, length_km: 27.05, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.5729, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-009", name: "Falla Tolhuaca Pemehue", top_center_lon: -71.7717, top_center_lat: -38.1722, strike_deg: 144.24, dip_deg: 87.0, length_km: 35.21, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5528, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-010", name: "Falla Bio-Bio Aluminé", top_center_lon: -71.2038, top_center_lat: -38.4679, strike_deg: 148.34, dip_deg: 72.0, length_km: 44.9, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.5985, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-011", name: "Falla Las Raices", top_center_lon: -71.4634, top_center_lat: -38.4819, strike_deg: 53.17, dip_deg: 87.0, length_km: 22.42, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.75, a: 2.5497, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-012", name: "Falla Sierra Nevada", top_center_lon: -71.4984, top_center_lat: -38.5817, strike_deg: 66.33, dip_deg: 87.0, length_km: 13.82, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.5161, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-013", name: "Falla Escorial", top_center_lon: -71.5135, top_center_lat: -38.6794, strike_deg: 214.49, dip_deg: 72.0, length_km: 41.28, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.6247, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-014", name: "Falla Sollipulli-Icalma", top_center_lon: -71.4234, top_center_lat: -38.9083, strike_deg: 56.5, dip_deg: 87.0, length_km: 51.72, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.6446, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-015", name: "Falla Catripulli", top_center_lon: -71.8275, top_center_lat: -39.3057, strike_deg: 122.21, dip_deg: 87.0, length_km: 55.05, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.6097, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-016", name: "Falla Villarrica-Quetrupillan-Lanin", top_center_lon: -71.8886, top_center_lat: -39.4364, strike_deg: 300.78, dip_deg: 87.0, length_km: 62.88, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.6281, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-017", name: "Falla Pellaifa", top_center_lon: -72.0565, top_center_lat: -39.5269, strike_deg: 130.34, dip_deg: 87.0, length_km: 30.33, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5456, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-018", name: "Falla Calafquen", top_center_lon: -72.0491, top_center_lat: -39.5749, strike_deg: 122.12, dip_deg: 87.0, length_km: 12.75, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.4746, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-019", name: "Falla Panguipulli", top_center_lon: -72.1634, top_center_lat: -39.743, strike_deg: 132.18, dip_deg: 87.0, length_km: 12.61, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.4746, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-020a", name: "Falla Riñihue-Choshuenco 020a", top_center_lon: -72.1495, top_center_lat: -39.8804, strike_deg: 121.42, dip_deg: 87.0, length_km: 37.26, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.571, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-020b", name: "Falla Riñihue-Choshuenco 020b", top_center_lon: -71.7078, top_center_lat: -40.1134, strike_deg: 112.85, dip_deg: 87.0, length_km: 31.57, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5478, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-021a", name: "Falla Llifen 021a", top_center_lon: -72.2072, top_center_lat: -40.2071, strike_deg: 112.09, dip_deg: 87.0, length_km: 10.63, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.45, a: 2.4594, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-021b", name: "Falla Llifen 021b", top_center_lon: -71.8118, top_center_lat: -40.3403, strike_deg: 112.59, dip_deg: 87.0, length_km: 23.02, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.5225, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-022", name: "Falla Futrono", top_center_lon: -72.2342, top_center_lat: -40.2289, strike_deg: 318.27, dip_deg: 87.0, length_km: 39.32, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.5739, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-023a", name: "Falla Pullehue-Cordon Caulle 023a", top_center_lon: -72.2861, top_center_lat: -40.4215, strike_deg: 132.59, dip_deg: 87.0, length_km: 33.97, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5502, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-023c", name: "Falla Pullehue-Cordon Caulle 023c", top_center_lon: -72.2221, top_center_lat: -40.5156, strike_deg: 128.41, dip_deg: 87.0, length_km: 14.89, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.4502, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-024", name: "Falla Osorno-Puntiagudo", top_center_lon: -72.3599, top_center_lat: -41.0233, strike_deg: 53.93, dip_deg: 87.0, length_km: 38.36, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5992, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-025", name: "Falla Calbuco-Reloncavi", top_center_lon: -72.4921, top_center_lat: -41.3752, strike_deg: 113.71, dip_deg: 87.0, length_km: 30.01, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.5456, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-026", name: "Falla Rio Puelo", top_center_lon: -72.2542, top_center_lat: -41.5844, strike_deg: 133.54, dip_deg: 87.0, length_km: 12.06, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.4746, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-027", name: "Falla Tagua-Tagua", top_center_lon: -72.1635, top_center_lat: -41.6745, strike_deg: 332.18, dip_deg: 87.0, length_km: 12.28, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.4746, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-028", name: "Falla Chacao", top_center_lon: -72.9745, top_center_lat: -41.8829, strike_deg: 120.44, dip_deg: 87.0, length_km: 52.46, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.6039, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-029", name: "Falla Estuario Reloncavi", top_center_lon: -72.4505, top_center_lat: -41.7075, strike_deg: 61.77, dip_deg: 87.0, length_km: 18.83, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 2.5285, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-030", name: "Falla Lago Cabrera", top_center_lon: -72.422, top_center_lat: -41.8342, strike_deg: 53.5, dip_deg: 87.0, length_km: 8.04, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.25, a: 2.454, b: 0.8654, rake_deg: -135.0 },
    CrustalFaultData { id: "CL-031", name: "Falla Huequi", top_center_lon: -72.6575, top_center_lat: -42.3152, strike_deg: 138.14, dip_deg: 87.0, length_km: 23.58, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.5225, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-032", name: "Falla Fiordo Reñihue", top_center_lon: -72.5897, top_center_lat: -42.5216, strike_deg: 136.79, dip_deg: 87.0, length_km: 69.49, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.639, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-033", name: "Falla Michimahuida", top_center_lon: -72.541, top_center_lat: -42.7766, strike_deg: 139.58, dip_deg: 87.0, length_km: 16.32, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 2.4799, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-034", name: "Falla Chaiten", top_center_lon: -72.8271, top_center_lat: -42.8601, strike_deg: 121.54, dip_deg: 87.0, length_km: 59.92, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.6252, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-035", name: "Falla Lago Yelcho", top_center_lon: -72.1484, top_center_lat: -43.3701, strike_deg: 127.04, dip_deg: 87.0, length_km: 56.2, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.6097, b: 0.8654, rake_deg: 45.0 },
    CrustalFaultData { id: "CL-036", name: "Aeropuerto", top_center_lon: -70.3671, top_center_lat: -23.2796, strike_deg: 17.13, dip_deg: 72.0, length_km: 41.02, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.2781, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-037a", name: "Alto Hospicio", top_center_lon: -70.0765, top_center_lat: -20.2817, strike_deg: 106.2, dip_deg: 72.0, length_km: 7.57, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.45, a: 2.0307, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-038", name: "Atajaña", top_center_lon: -70.1477, top_center_lat: -19.298, strike_deg: 70.63, dip_deg: 72.0, length_km: 30.74, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.1942, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-039", name: "Bajo Molle", top_center_lon: -70.0949, top_center_lat: -20.3029, strike_deg: 279.3, dip_deg: 37.0, length_km: 8.35, width_km: 33.23, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 2.0907, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-040", name: "Bolfin", top_center_lon: -70.4768, top_center_lat: -23.9174, strike_deg: 341.39, dip_deg: 87.0, length_km: 18.11, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 2.1919, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-041", name: "Caleta Herradura", top_center_lon: -70.5605, top_center_lat: -23.2929, strike_deg: 347.65, dip_deg: 72.0, length_km: 22.1, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.75, a: 2.2077, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-042", name: "Cavancha", top_center_lon: -70.1141, top_center_lat: -20.2365, strike_deg: 93.13, dip_deg: 72.0, length_km: 8.18, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.45, a: 2.0307, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-043", name: "Chomache", top_center_lon: -70.0808, top_center_lat: -21.1132, strike_deg: 328.01, dip_deg: 72.0, length_km: 24.53, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.1818, b: 0.8103, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-044a", name: "Chuculay 1", top_center_lon: -69.8985, top_center_lat: -21.0865, strike_deg: 86.93, dip_deg: 72.0, length_km: 10.82, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.0599, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-044b", name: "Chuculay 2", top_center_lon: -69.8688, top_center_lat: -21.1025, strike_deg: 83.83, dip_deg: 72.0, length_km: 14.18, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 2.0859, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-044c", name: "Chuculay 3", top_center_lon: -69.8184, top_center_lat: -21.1254, strike_deg: 81.35, dip_deg: 72.0, length_km: 29.03, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.1941, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-044d", name: "Chuculay 4", top_center_lon: -69.903, top_center_lat: -21.1453, strike_deg: 88.45, dip_deg: 72.0, length_km: 5.36, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.35, a: 2.0269, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-044e", name: "Chuculay 5", top_center_lon: -69.875, top_center_lat: -21.1579, strike_deg: 81.34, dip_deg: 72.0, length_km: 12.61, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.65, a: 2.0918, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-044f", name: "Chuculay 6", top_center_lon: -69.861, top_center_lat: -21.1822, strike_deg: 84.33, dip_deg: 72.0, length_km: 10.08, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.55, a: 2.0602, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-045", name: "Coloso", top_center_lon: -70.3982, top_center_lat: -24.0192, strike_deg: 350.1, dip_deg: 87.0, length_km: 72.82, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.25, a: 2.3278, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-046", name: "de Atacama segmento Salar del Carmen?", top_center_lon: -70.0382, top_center_lat: -22.8762, strike_deg: 11.18, dip_deg: 72.0, length_km: 257.38, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.85, a: 2.4891, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-047", name: "Jorgiño", top_center_lon: -70.559, top_center_lat: -23.358, strike_deg: 145.75, dip_deg: 72.0, length_km: 8.6, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.35, a: 2.1931, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-049", name: "Mejillones", top_center_lon: -70.4986, top_center_lat: -23.2548, strike_deg: 0.94, dip_deg: 72.0, length_km: 36.51, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 2.2559, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-050", name: "Mititus", top_center_lon: -70.1798, top_center_lat: -22.839, strike_deg: 3.79, dip_deg: 72.0, length_km: 23.37, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.232, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-051", name: "Ordoñez", top_center_lon: -70.2527, top_center_lat: -23.1336, strike_deg: 17.91, dip_deg: 72.0, length_km: 37.18, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 2.2743, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-052", name: "Paranal", top_center_lon: -70.3611, top_center_lat: -24.6188, strike_deg: 9.86, dip_deg: 72.0, length_km: 88.76, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 2.3593, b: 0.8103, rake_deg: -90.0 },
    CrustalFaultData { id: "CL-053", name: "Pisagua", top_center_lon: -70.0627, top_center_lat: -19.5768, strike_deg: 69.84, dip_deg: 72.0, length_km: 23.02, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 2.1545, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-054", name: "Salar Grande", top_center_lon: -70.0264, top_center_lat: -21.0006, strike_deg: 154.53, dip_deg: 72.0, length_km: 44.53, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.15, a: 2.2501, b: 0.8103, rake_deg: 180.0 },
    CrustalFaultData { id: "CL-055", name: "Zofri", top_center_lon: -70.0643, top_center_lat: -20.2056, strike_deg: 88.91, dip_deg: 72.0, length_km: 18.98, width_km: 21.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.75, a: 2.121, b: 0.8103, rake_deg: 90.0 },
    CrustalFaultData { id: "CL-056b", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -72.4638, top_center_lat: -53.5343, strike_deg: 304.55, dip_deg: 87.0, length_km: 223.75, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.85, a: 4.4889, b: 1.0, rake_deg: -45.0 },
    CrustalFaultData { id: "CL-056c", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -69.3782, top_center_lat: -54.2619, strike_deg: 284.75, dip_deg: 87.0, length_km: 84.64, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.35, a: 4.3136, b: 1.0, rake_deg: -45.0 },
    CrustalFaultData { id: "CL-056d", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -68.8696, top_center_lat: -54.402, strike_deg: 104.34, dip_deg: 87.0, length_km: 44.17, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 4.2071, b: 1.0, rake_deg: -45.0 },
    CrustalFaultData { id: "CL-056e", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -69.8015, top_center_lat: -54.1361, strike_deg: 286.71, dip_deg: 87.0, length_km: 38.45, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 7.05, a: 4.1923, b: 1.0, rake_deg: -45.0 },
    CrustalFaultData { id: "CL-056g", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -70.6527, top_center_lat: -54.1799, strike_deg: 305.99, dip_deg: 87.0, length_km: 27.14, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 4.139, b: 1.0, rake_deg: -45.0 },
    CrustalFaultData { id: "CL-056h", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -69.8612, top_center_lat: -54.3256, strike_deg: 257.6, dip_deg: 87.0, length_km: 36.39, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.95, a: 4.1746, b: 1.0, rake_deg: -45.0 },
    CrustalFaultData { id: "CL-056i", name: "Falla Lago Fagnano, sección occidental", top_center_lon: -68.9981, top_center_lat: -54.4694, strike_deg: 110.95, dip_deg: 87.0, length_km: 25.36, width_km: 20.03, ztor_km: 0.0, m_min: 6.05, m_max: 6.85, a: 4.1348, b: 1.0, rake_deg: -45.0 },
];

/// Las 113 fallas corticales activas de Chile del modelo GEM SARA, como
/// [`FaultSource`] listas para usar con una GMPE cortical (BSSA14/ASK14) y
/// distancia Rjb.
/// Clasifica el mecanismo desde el `rake` real con la convención de BSSA14
/// (`boore_2014.py`: rumbo si \|rake\|<=30 o >=150, inversa si
/// 30<rake<150, normal en el resto) — DISTINTA de la de WC1994 (ver
/// [`crate::scalerel::wc1994_mechanism_from_rake`]); cada GMPE/MSR clasifica
/// el mismo rake crudo con su propia convención, no hay un `mechanism` único.
fn bssa14_mechanism_from_rake(rake_deg: f64) -> FaultMechanism {
    if rake_deg.abs() <= 30.0 || rake_deg.abs() >= 150.0 {
        FaultMechanism::StrikeSlip
    } else if rake_deg > 0.0 {
        FaultMechanism::Reverse
    } else {
        FaultMechanism::Normal
    }
}

pub fn crustal_faults() -> Vec<FaultSource> {
    CRUSTAL_FAULTS
        .iter()
        .map(|f| FaultSource {
            rupture: Rupture {
                top_center_lon: f.top_center_lon,
                top_center_lat: f.top_center_lat,
                strike_deg: f.strike_deg,
                dip_deg: f.dip_deg,
                length_km: f.length_km,
                width_km: f.width_km,
                ztor_km: f.ztor_km,
            },
            gr: GutenbergRichter { a: f.a, b: f.b, m_min: f.m_min, m_max: f.m_max },
            metric: DistanceMetric::Rjb,
            msr: MagAreaScaling::WellsCoppersmith1994 {
                mechanism: wc1994_mechanism_from_rake(f.rake_deg),
            },
            // ruptAspectRatio real de las 113 fallas CL-* en ssm.xml (uniforme).
            rupture_aspect_ratio: 1.5,
        })
        .collect()
}

/// Identificador GEM (`id`) y nombre real de cada falla cortical, en el mismo
/// orden que [`crustal_faults`] — para etiquetar resultados (p. ej. qué falla
/// domina una desagregación) sin repetir los 113 nombres en el llamador.
pub fn crustal_fault_names() -> Vec<(&'static str, &'static str)> {
    CRUSTAL_FAULTS.iter().map(|f| (f.id, f.name)).collect()
}

/// Mecanismo de cada falla cortical según la convención de BSSA14, en el
/// mismo orden que [`crustal_faults`] — BSSA14 lo necesita por evento, no hay
/// un `Source` genérico que lo cargue (ver [`chile_hazard_curve`], que agrupa
/// por mecanismo para evaluarlo correctamente en vez de usar `Unspecified`
/// para las 113 a la vez).
pub fn crustal_mechanisms() -> Vec<FaultMechanism> {
    CRUSTAL_FAULTS.iter().map(|f| bssa14_mechanism_from_rake(f.rake_deg)).collect()
}

struct InterfaceZoneData {
    label: &'static str,
    a: f64,
    b: f64,
    m_min: f64,
    m_max: f64,
    depth_km: f64,
    /// Ancho sismogénico real (km, perpendicular al rumbo) — distancia 3D
    /// real entre el borde superior y el inferior de `ssm.xml` (promediada
    /// en varios puntos a lo largo del rumbo), NO estimado de un bounding
    /// box lon/lat (ver `AreaSource::with_scaling`: una zona larga y curva
    /// tiene un bounding box dominado por su largo, no por su ancho).
    width_km: f64,
    /// Rumbo real de la zona (grados, azimut desde el norte) — promedio
    /// ponderado por longitud de los segmentos del borde superior real de
    /// `ssm.xml`. Necesario para que `AreaSource::with_scaling` reduzca solo
    /// la componente de distancia perpendicular al rumbo, no la distancia
    /// horizontal total (ver docstring de `with_scaling`).
    strike_deg: f64,
    polygon: &'static [(f64, f64)],
}

const SUR_POLYGON: [(f64, f64); 16] = [(-75.9187, -45.4117), (-75.8056, -44.596), (-75.5423, -42.794), (-75.266, -40.8287), (-74.8556, -38.673), (-74.2326, -36.5217), (-73.4191, -34.6614), (-72.8683, -33.2698), (-71.0284, -33.3452), (-71.6186, -35.299), (-72.4907, -36.9068), (-73.0623, -38.9244), (-72.7963, -40.9866), (-73.1608, -42.9681), (-73.3482, -44.7421), (-73.4259, -45.557)];
const CENTRO_POLYGON: [(f64, f64); 10] = [(-72.8683, -33.2698), (-72.7177, -32.5632), (-72.4005, -30.3563), (-72.1178, -28.3817), (-71.7962, -27.0022), (-70.0328, -27.109), (-70.3202, -28.6483), (-70.5473, -30.4652), (-70.8698, -32.8041), (-71.0284, -33.3452)];
const NORTE_POLYGON: [(f64, f64); 10] = [(-71.7962, -27.0022), (-71.6755, -26.189), (-71.3229, -23.9816), (-71.1681, -21.9941), (-71.2475, -21.0542), (-69.3066, -20.6961), (-69.1695, -22.0653), (-69.5763, -24.1304), (-69.9157, -26.469), (-70.0328, -27.109)];
const EXTREMO_NORTE_POLYGON: [(f64, f64); 10] = [(-71.2475, -21.0542), (-71.3217, -20.165), (-71.8979, -18.8209), (-73.0781, -17.7228), (-74.68, -16.5327), (-73.7472, -15.3715), (-72.0299, -16.4059), (-70.583, -17.9374), (-69.4002, -19.7458), (-69.3066, -20.6961)];

/// Los 4 segmentos reales del contacto interplaca (megathrust) chileno
/// (`ssm.xml` ids i03-i06, "Interface Segment 1-4"), como datos crudos --
/// ver [`interface_zones`] para las [`AreaSource`] listas para usar.
const INTERFACE_ZONES: [InterfaceZoneData; 4] = [
    InterfaceZoneData { label: "Interface Segment 1 (Segmento 1 \"Sur\" (Valdivia/Maule))", a: 5.42253186232, b: 0.996736988704, m_min: 6.5, m_max: 9.6, depth_km: 34.71, width_km: 192.3, strike_deg: 11.34, polygon: &SUR_POLYGON },
    InterfaceZoneData { label: "Interface Segment 2 (Segmento 2 \"Centro\" (Valparaiso/Coquimbo))", a: 5.42249061423, b: 0.950987028207, m_min: 6.5, m_max: 8.6, depth_km: 34.67, width_km: 184.0, strike_deg: 8.5, polygon: &CENTRO_POLYGON },
    InterfaceZoneData { label: "Interface Segment 3 (Segmento 3 \"Norte\" (Atacama))", a: 4.65442063249, b: 0.838124908707, m_min: 6.5, m_max: 8.5, depth_km: 40.07, width_km: 199.8, strike_deg: 4.81, polygon: &NORTE_POLYGON },
    InterfaceZoneData { label: "Interface Segment 4 (Segmento 4 \"Extremo Norte\" (Arica/Iquique))", a: 5.48700845325, b: 1.01033366493, m_min: 6.5, m_max: 8.8, depth_km: 40.38, width_km: 197.7, strike_deg: 324.02, polygon: &EXTREMO_NORTE_POLYGON },
];

/// Las 4 zonas de interfase (megathrust) de Chile, como [`AreaSource`] listas
/// para usar con `Montalva17::interface()`.
pub fn interface_zones() -> Vec<AreaSource> {
    INTERFACE_ZONES
        .iter()
        .map(|z| {
            AreaSource::with_scaling(
                z.polygon.to_vec(),
                z.depth_km,
                GutenbergRichter { a: z.a, b: z.b, m_min: z.m_min, m_max: z.m_max },
                ZONE_GRID_KM,
                AreaScaling {
                    metric: DistanceMetric::Rrup,
                    msr: MagAreaScaling::StrasserInterface,
                    max_width_km: z.width_km,
                    strike_deg: z.strike_deg,
                },
            )
        })
        .collect()
}

/// Nombre real de cada segmento de interfase, en el mismo orden que
/// [`interface_zones`].
pub fn interface_zone_labels() -> Vec<&'static str> {
    INTERFACE_ZONES.iter().map(|z| z.label).collect()
}

/// Zona intraslab: agregado real de `pointSource` GEM SARA dentro de Chile,
/// por banda de latitud (misma banda que su segmento de interfase homonimo)
/// Y por banda de profundidad real (5 bandas por zona, ver
/// `intraslab_zones()`) -- la profundidad hipocentral real esta fuertemente
/// correlacionada con la posicion (correlacion profundidad-longitud 0.65-0.90
/// medida en los ~25000 puntos reales: los eventos mas profundos caen mas al
/// este/interior, seguiendo el buzamiento de la placa), asi que agregar TODO
/// en una sola profundidad promedio perdia esa estructura real -- ver
/// `validation/README.md`. `n_points` = cantidad de celdas agregadas
/// (trazabilidad).
struct IntraslabZoneData {
    label: &'static str,
    a: f64,
    b: f64,
    m_min: f64,
    m_max: f64,
    depth_km: f64,
    n_points: u32,
    polygon: &'static [(f64, f64)],
}

const INTRASLAB_ZONES: [IntraslabZoneData; 20] = [
    IntraslabZoneData { label: "Intraslab Segmento 1 \"Sur\" (Valdivia/Maule) (banda profundidad 1/5: 69.1-96.5 km)", a: 4.1563, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 85.71, n_points: 1976, polygon: &[(-73.4778, -45.3857), (-70.4691, -45.3857), (-70.4691, -33.3226), (-73.4778, -33.3226)] },
    IntraslabZoneData { label: "Intraslab Segmento 1 \"Sur\" (Valdivia/Maule) (banda profundidad 2/5: 96.5-115.5 km)", a: 4.1563, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 105.61, n_points: 1976, polygon: &[(-73.4778, -45.3857), (-69.9174, -45.3857), (-69.9174, -33.3022), (-73.4778, -33.3022)] },
    IntraslabZoneData { label: "Intraslab Segmento 1 \"Sur\" (Valdivia/Maule) (banda profundidad 3/5: 115.5-137.0 km)", a: 4.1563, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 126.15, n_points: 1976, polygon: &[(-73.1146, -45.3766), (-69.1842, -45.3766), (-69.1842, -33.3022), (-73.1146, -33.3022)] },
    IntraslabZoneData { label: "Intraslab Segmento 1 \"Sur\" (Valdivia/Maule) (banda profundidad 4/5: 137.0-159.4 km)", a: 4.1563, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 148.1, n_points: 1976, polygon: &[(-72.7515, -45.3679), (-68.3541, -45.3679), (-68.3541, -33.3017), (-72.7515, -33.3017)] },
    IntraslabZoneData { label: "Intraslab Segmento 1 \"Sur\" (Valdivia/Maule) (banda profundidad 5/5: 159.4-209.7 km)", a: 4.1571, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 175.17, n_points: 1980, polygon: &[(-72.4009, -45.3576), (-67.2004, -45.3576), (-67.2004, -33.3017), (-72.4009, -33.3017)] },
    IntraslabZoneData { label: "Intraslab Segmento 2 \"Centro\" (Valparaiso/Coquimbo) (banda profundidad 1/5: 70.6-108.1 km)", a: 3.8725, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 95.41, n_points: 1028, polygon: &[(-71.0977, -33.2875), (-68.649, -33.2875), (-68.649, -27.0003), (-71.0977, -27.0003)] },
    IntraslabZoneData { label: "Intraslab Segmento 2 \"Centro\" (Valparaiso/Coquimbo) (banda profundidad 2/5: 108.1-124.5 km)", a: 3.8725, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 117.05, n_points: 1028, polygon: &[(-70.4895, -33.2963), (-67.9315, -33.2963), (-67.9315, -27.077), (-70.4895, -27.077)] },
    IntraslabZoneData { label: "Intraslab Segmento 2 \"Centro\" (Valparaiso/Coquimbo) (banda profundidad 3/5: 124.5-137.7 km)", a: 3.8725, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 130.76, n_points: 1028, polygon: &[(-70.0185, -33.2963), (-66.5375, -33.2963), (-66.5375, -27.075), (-70.0185, -27.075)] },
    IntraslabZoneData { label: "Intraslab Segmento 2 \"Centro\" (Valparaiso/Coquimbo) (banda profundidad 4/5: 137.7-152.5 km)", a: 3.8725, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 144.12, n_points: 1028, polygon: &[(-69.4999, -33.282), (-66.0025, -33.282), (-66.0025, -27.0711), (-69.4999, -27.0711)] },
    IntraslabZoneData { label: "Intraslab Segmento 2 \"Centro\" (Valparaiso/Coquimbo) (banda profundidad 5/5: 152.5-197.9 km)", a: 3.8742, b: 0.8458, m_min: 5.5, m_max: 7.5, depth_km: 166.58, n_points: 1032, polygon: &[(-68.9937, -33.2988), (-66.0025, -33.2988), (-66.0025, -27.0689), (-68.9937, -27.0689)] },
    IntraslabZoneData { label: "Intraslab Segmento 3 \"Norte\" (Atacama) (banda profundidad 1/5: 83.1-106.2 km)", a: 4.4411, b: 0.8693, m_min: 5.5, m_max: 8.7, depth_km: 96.45, n_points: 1215, polygon: &[(-70.0828, -26.9994), (-68.0749, -26.9994), (-68.0749, -21.0595), (-70.0828, -21.0595)] },
    IntraslabZoneData { label: "Intraslab Segmento 3 \"Norte\" (Atacama) (banda profundidad 2/5: 106.2-124.2 km)", a: 4.431, b: 0.8652, m_min: 5.5, m_max: 8.7, depth_km: 114.45, n_points: 1215, polygon: &[(-69.4476, -26.997), (-67.5074, -26.997), (-67.5074, -21.0595), (-69.4476, -21.0595)] },
    IntraslabZoneData { label: "Intraslab Segmento 3 \"Norte\" (Atacama) (banda profundidad 3/5: 124.2-148.9 km)", a: 4.4345, b: 0.8666, m_min: 5.5, m_max: 8.7, depth_km: 136.16, n_points: 1215, polygon: &[(-68.809, -26.9919), (-66.7891, -26.9919), (-66.7891, -21.0583), (-68.809, -21.0583)] },
    IntraslabZoneData { label: "Intraslab Segmento 3 \"Norte\" (Atacama) (banda profundidad 4/5: 149.0-181.5 km)", a: 4.4345, b: 0.8666, m_min: 5.5, m_max: 8.7, depth_km: 163.99, n_points: 1215, polygon: &[(-68.1047, -26.985), (-66.0742, -26.985), (-66.0742, -21.0546), (-68.1047, -21.0546)] },
    IntraslabZoneData { label: "Intraslab Segmento 3 \"Norte\" (Atacama) (banda profundidad 5/5: 181.5-273.2 km)", a: 4.4224, b: 0.8613, m_min: 5.5, m_max: 8.7, depth_km: 214.07, n_points: 1216, polygon: &[(-67.514, -26.2192), (-66.0008, -26.2192), (-66.0008, -21.0546), (-67.514, -21.0546)] },
    IntraslabZoneData { label: "Intraslab Segmento 4 \"Extremo Norte\" (Arica/Iquique) (banda profundidad 1/5: 85.7-126.0 km)", a: 4.2597, b: 0.8613, m_min: 5.5, m_max: 8.7, depth_km: 110.39, n_points: 836, polygon: &[(-71.3201, -21.0496), (-68.5092, -21.0496), (-68.5092, -17.5032), (-71.3201, -17.5032)] },
    IntraslabZoneData { label: "Intraslab Segmento 4 \"Extremo Norte\" (Arica/Iquique) (banda profundidad 2/5: 126.0-158.5 km)", a: 4.2597, b: 0.8613, m_min: 5.5, m_max: 8.7, depth_km: 141.47, n_points: 836, polygon: &[(-70.4835, -21.0496), (-67.7014, -21.0496), (-67.7014, -17.5003), (-70.4835, -17.5003)] },
    IntraslabZoneData { label: "Intraslab Segmento 4 \"Extremo Norte\" (Arica/Iquique) (banda profundidad 3/5: 158.5-199.9 km)", a: 4.2597, b: 0.8613, m_min: 5.5, m_max: 8.7, depth_km: 178.72, n_points: 836, polygon: &[(-69.8131, -21.0455), (-67.0165, -21.0455), (-67.0165, -17.5102), (-69.8131, -17.5102)] },
    IntraslabZoneData { label: "Intraslab Segmento 4 \"Extremo Norte\" (Arica/Iquique) (banda profundidad 4/5: 199.9-245.0 km)", a: 4.2597, b: 0.8613, m_min: 5.5, m_max: 8.7, depth_km: 222.67, n_points: 836, polygon: &[(-69.0458, -21.049), (-66.3386, -21.049), (-66.3386, -17.5004), (-69.0458, -17.5004)] },
    IntraslabZoneData { label: "Intraslab Segmento 4 \"Extremo Norte\" (Arica/Iquique) (banda profundidad 5/5: 245.0-313.1 km)", a: 4.2597, b: 0.8613, m_min: 5.5, m_max: 8.7, depth_km: 268.99, n_points: 836, polygon: &[(-68.263, -21.049), (-66.0129, -21.049), (-66.0129, -17.5004), (-68.263, -17.5004)] },
];

/// Las 20 sub-zonas intraslab de Chile (4 zonas x 5 bandas de profundidad
/// real), como [`AreaSource`] listas para usar con
/// `Montalva17::intraslab(depth_km)` -- una instancia de GMPE por sub-zona,
/// con la profundidad real de esa banda (difiere norte/sur Y por banda).
pub fn intraslab_zones() -> Vec<AreaSource> {
    INTRASLAB_ZONES
        .iter()
        .map(|z| {
            // Rhypo, no Rjb/Rrup: declarado explícitamente (en vez de usar
            // `AreaSource::new`) para dejar registrado que la ausencia de
            // corrección por tamaño de ruptura acá es intencional, no un
            // olvido — ver `AreaSource::with_scaling`.
            AreaSource::with_scaling(
                z.polygon.to_vec(),
                z.depth_km,
                GutenbergRichter { a: z.a, b: z.b, m_min: z.m_min, m_max: z.m_max },
                ZONE_GRID_KM,
                AreaScaling {
                    metric: DistanceMetric::Rhypo,
                    msr: MagAreaScaling::StrasserIntraslab,
                    max_width_km: f64::INFINITY, // ignorado: Rhypo no aplica la correccion de ancho.
                    strike_deg: 0.0,             // ignorado: idem, no hay reduccion perpendicular.
                },
            )
        })
        .collect()
}

/// Profundidad representativa (km) de cada zona intraslab, en el mismo orden
/// que [`intraslab_zones`] -- para construir `Montalva17::intraslab(depth)`
/// por zona sin repetir los numeros crudos en el llamador.
pub fn intraslab_depths_km() -> Vec<f64> {
    INTRASLAB_ZONES.iter().map(|z| z.depth_km).collect()
}

/// Nombre real y cantidad de celdas `pointSource` GEM agregadas, por zona
/// intraslab (trazabilidad de la agregación), en el mismo orden que
/// [`intraslab_zones`].
pub fn intraslab_zone_labels() -> Vec<(&'static str, u32)> {
    INTRASLAB_ZONES.iter().map(|z| (z.label, z.n_points)).collect()
}

/// Curva de peligro combinada de Chile completo en un sitio: suma la
/// contribución de las 113 fallas corticales (BSSA14, Rjb), las 4 zonas de
/// interfase (`Montalva17::interface()`, Rrup aprox.) y las 20 sub-zonas
/// intraslab (`Montalva17::intraslab(depth)` — una instancia por sub-zona,
/// con su profundidad real). Cada grupo es internamente homogéneo en GMPE, así que
/// se evalúa con [`hazard::hazard_curve`] por separado y se suman las tasas
/// vía [`hazard::sum_curves`] — matemáticamente idéntico a una integral con
/// GMPE por fuente (que `hazard_curve` no soporta en v1, ver `hazard.rs`).
pub fn chile_hazard_curve(site: (f64, f64, f64), im: Im, levels: &[f64], dm: f64) -> Vec<f64> {
    chile_hazard_curve_batch(&[site], im, levels, dm).pop().expect("un sitio de entrada da una curva de salida")
}

/// Igual que [`chile_hazard_curve`], pero para muchos sitios a la vez —
/// construye la zonación completa (113 fallas corticales + 4 zonas
/// interfase + 20 sub-zonas intraslab, con la discretización en grilla de
/// cada `AreaSource`) UNA SOLA VEZ y la reusa para todos los `sites`, en vez
/// de reconstruirla por sitio como haría llamar a `chile_hazard_curve` en un
/// bucle. Pensado para generar mapas de peligro (grilla de sitios) — ver
/// `asperity-cli`, subcomando `map`.
pub fn chile_hazard_curve_batch(sites: &[(f64, f64, f64)], im: Im, levels: &[f64], dm: f64) -> Vec<Vec<f64>> {
    let crustal = crustal_faults();
    let mechanisms = crustal_mechanisms();
    let mech_groups: Vec<(FaultMechanism, Vec<&dyn Source>)> =
        [FaultMechanism::StrikeSlip, FaultMechanism::Reverse, FaultMechanism::Normal]
            .into_iter()
            .filter_map(|mech| {
                let group: Vec<&dyn Source> = crustal
                    .iter()
                    .zip(&mechanisms)
                    .filter(|(_, &m)| m == mech)
                    .map(|(f, _)| f as &dyn Source)
                    .collect();
                (!group.is_empty()).then_some((mech, group))
            })
            .collect();

    let interface = interface_zones();
    let interface_refs: Vec<&dyn Source> = interface.iter().map(|z| z as &dyn Source).collect();

    let intraslab: Vec<(AreaSource, f64)> = intraslab_zones().into_iter().zip(intraslab_depths_km()).collect();

    sites
        .iter()
        .map(|&site| {
            let mut curves = Vec::new();
            for (mech, group) in &mech_groups {
                curves.push(hazard::hazard_curve(&Bssa14 { mech: *mech }, group, site, im, levels, dm));
            }
            curves.push(hazard::hazard_curve(&Montalva17::interface(), &interface_refs, site, im, levels, dm));
            for (zone, depth) in &intraslab {
                let refs: [&dyn Source; 1] = [zone as &dyn Source];
                curves.push(hazard::hazard_curve(&Montalva17::intraslab(*depth), &refs, site, im, levels, dm));
            }
            hazard::sum_curves(&curves)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::source::Source;

    #[test]
    fn crustal_faults_count_and_geometry() {
        let faults = crustal_faults();
        assert_eq!(faults.len(), 113);
        for f in &faults {
            assert!(f.rupture.length_km > 0.0);
            assert!(f.rupture.width_km > 0.0);
            assert!(f.gr.b > 0.0 && f.gr.b < 2.0);
            assert!(f.gr.m_max > f.gr.m_min);
        }
    }

    #[test]
    fn interface_zones_count_and_geometry() {
        let zones = interface_zones();
        assert_eq!(zones.len(), 4);
        for z in &zones {
            assert!(z.gr.b > 0.0 && z.gr.b < 2.0);
            assert!(z.gr.m_max > 9.0 || z.gr.m_max > z.gr.m_min);
            // El poligono real debe producir una distribucion de distancia no vacia.
            let d = z.distance_distribution(-71.5, -33.0, 8.0);
            assert!(!d.is_empty());
            let total_w: f64 = d.iter().map(|(w, _)| w).sum();
            assert!((total_w - 1.0).abs() < 1e-6);
        }
    }

    // Las 3 tests siguientes anclan cada componente contra una corrida real de
    // OpenQuake hazardlib (mismas fuentes exactas — `ssm_chile.xml` — mismas
    // GMPEs) para Santiago. Ver metodología completa, valores de referencia y
    // discusión de las brechas en `validation/README.md`. La banda de
    // tolerancia es ancha a propósito: asperity v1 usa geometría de ruptura
    // FIJA (sin escalamiento M→área) y aproxima interfase/intraslab por
    // distancia hipocentral — una brecha real y ya documentada, no un bug.
    // Estos tests no exigen paridad exacta, solo detectan una regresión
    // gruesa (p. ej. una zona que deja de sumar, un factor de escala roto).

    #[test]
    fn openquake_reference_crustal_only() {
        let santiago = (-70.65, -33.45, 500.0);
        let levels = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];
        // Tasas de referencia de hazardlib (BooreEtAl2014, rake real por
        // falla desde ssm.xml), poe(1 año) invertido a tasa vía -ln(1-poe).
        let oq_reference = [0.0017713, 0.0012640, 0.0005520, 0.0002441, 0.0000574, 0.00001258, 0.000003457];

        let faults = crustal_faults();
        let mechanisms = crustal_mechanisms();
        let mut curves = Vec::new();
        for mech in [FaultMechanism::StrikeSlip, FaultMechanism::Reverse, FaultMechanism::Normal] {
            let group: Vec<&dyn Source> = faults
                .iter()
                .zip(&mechanisms)
                .filter(|(_, &m)| m == mech)
                .map(|(f, _)| f as &dyn Source)
                .collect();
            curves.push(hazard::hazard_curve(&Bssa14 { mech }, &group, santiago, Im::Pga, &levels, 0.1));
        }
        let curve = hazard::sum_curves(&curves);
        for (i, (&asp, &oq)) in curve.iter().zip(&oq_reference).enumerate() {
            let ratio = oq / asp;
            assert!(
                (0.15..=2.5).contains(&ratio),
                "nivel {} g: asperity={asp:.3e} oq={oq:.3e} ratio={ratio:.3} fuera de banda",
                levels[i]
            );
        }
    }

    #[test]
    fn openquake_reference_interface_only() {
        let santiago = (-70.65, -33.45, 500.0);
        let levels = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];
        // Tasas de referencia de hazardlib (MontalvaEtAl2017SInter, geometría
        // de falla compleja real con StrasserInterface MSR).
        let oq_reference = [0.02842, 0.01234, 0.004167, 0.001911, 0.0005978, 0.0002024, 0.0000853];

        let zones = interface_zones();
        let refs: Vec<&dyn Source> = zones.iter().map(|z| z as &dyn Source).collect();
        let curve = hazard::hazard_curve(&Montalva17::interface(), &refs, santiago, Im::Pga, &levels, 0.1);
        // Con reduccion SOLO perpendicular al rumbo real (v2 refinado): ratio
        // 0.66-1.12, mucho mas parejo que el 0.43-1.02 de la version
        // isotropica (que sobre-corregia la cola alta al reducir tambien la
        // componente a lo largo del rumbo, ya cubierta por la grilla). Ver
        // validation/README.md para el detalle.
        for (i, (&asp, &oq)) in curve.iter().zip(&oq_reference).enumerate() {
            let ratio = oq / asp;
            assert!(
                (0.6..=1.2).contains(&ratio),
                "nivel {} g: asperity={asp:.3e} oq={oq:.3e} ratio={ratio:.3} fuera de banda",
                levels[i]
            );
        }
    }

    #[test]
    fn openquake_reference_intraslab_only() {
        let santiago = (-70.65, -33.45, 500.0);
        let levels = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];
        // Tasas de referencia de hazardlib (MontalvaEtAl2017SSlab, 25 284
        // pointSource reales con profundidad propia por celda).
        let oq_reference = [0.06728, 0.025692, 0.0077752, 0.0034033, 0.0010273, 0.00034434, 0.00014574];

        let mut curves = Vec::new();
        for (zone, depth) in intraslab_zones().iter().zip(intraslab_depths_km()) {
            let refs: [&dyn Source; 1] = [zone as &dyn Source];
            curves.push(hazard::hazard_curve(&Montalva17::intraslab(depth), &refs, santiago, Im::Pga, &levels, 0.1));
        }
        let curve = hazard::sum_curves(&curves);
        // Con profundidad real por banda (v2, 20 sub-zonas): ratio 1.21-1.70,
        // mucho mas parejo que el 1.44-4.06 con una sola profundidad promedio
        // por zona (4 zonas) -- ver validation/README.md.
        for (i, (&asp, &oq)) in curve.iter().zip(&oq_reference).enumerate() {
            let ratio = oq / asp;
            assert!(
                (1.0..=2.0).contains(&ratio),
                "nivel {} g: asperity={asp:.3e} oq={oq:.3e} ratio={ratio:.3} fuera de banda",
                levels[i]
            );
        }
    }

    #[test]
    fn chile_hazard_curve_decreases_and_is_positive_for_santiago() {
        // Santiago (vs30 generico de suelo firme): debe haber peligro real
        // (fallas corticales + interfase + intraslab contribuyen), y la curva
        // debe ser monotona no creciente en nivel (como toda curva de peligro).
        let santiago = (-70.65, -33.45, 500.0);
        let levels = [0.05, 0.1, 0.2, 0.4, 0.8, 1.2];
        let curve = chile_hazard_curve(santiago, Im::Pga, &levels, 0.1);
        assert_eq!(curve.len(), levels.len());
        assert!(curve[0] > 0.0, "peligro nulo en el primer nivel: {curve:?}");
        for w in curve.windows(2) {
            assert!(w[0] >= w[1], "curva no monotona: {curve:?}");
        }
    }

    #[test]
    fn chile_hazard_curve_is_higher_near_the_trench_than_far_inland() {
        // Sanity check geografico: un sitio en la costa (cerca del contacto
        // interplaca real) debe tener mayor peligro que uno lejos hacia el
        // este (Argentina), a igualdad de todo lo demas -- confirma que la
        // geometria real de las zonas (no solo el conteo de fuentes) mueve el
        // resultado.
        let coast = (-71.6, -33.3, 500.0);
        let far_east = (-65.0, -33.3, 500.0);
        let levels = [0.2];
        let coast_curve = chile_hazard_curve(coast, Im::Pga, &levels, 0.1);
        let inland_curve = chile_hazard_curve(far_east, Im::Pga, &levels, 0.1);
        assert!(
            coast_curve[0] > inland_curve[0],
            "costa={:?} lejos={:?}",
            coast_curve,
            inland_curve
        );
    }

    #[test]
    fn intraslab_zones_count_and_depths() {
        // 4 zonas x 5 bandas de profundidad real cada una (ver chile.rs).
        let zones = intraslab_zones();
        assert_eq!(zones.len(), 20);
        let depths = intraslab_depths_km();
        assert_eq!(depths.len(), 20);
        // Dentro de cada zona (5 bandas consecutivas), la profundidad crece
        // por construccion (se ordeno por profundidad real antes de agrupar).
        for zone_depths in depths.chunks(5) {
            for w in zone_depths.windows(2) {
                assert!(w[1] >= w[0] - 1e-9, "profundidades dentro de zona: {zone_depths:?}");
            }
        }
        for z in &zones {
            assert!(z.gr.b > 0.0 && z.gr.b < 2.0);
        }
    }
}

