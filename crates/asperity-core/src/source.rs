//! Fuente sísmica: geometría + recurrencia G-R.
//!
//! La integral de peligro clásica (Cornell-McGuire) asume que, dentro de una
//! fuente, dónde ocurre un sismo es independiente de su magnitud: la
//! distribución de distancia fuente-sitio se puede precalcular una sola vez
//! ([`Source::distance_distribution`]) y reusarse para cada bin de magnitud
//! de la G-R — así `hazard_curve` suma sobre M (bines de la G-R) y sobre R
//! (esta distribución) para cada fuente.

use tremor_core::distance::Rupture;
use tremor_core::shakemap::DistanceMetric;
use tremor_core::Site as TremorSite;

use crate::recurrence::GutenbergRichter;
use crate::scalerel::MagAreaScaling;

/// Fuente sísmica: da su G-R y su distribución de distancia al sitio.
/// Implementada por [`PointSource`], [`AreaSource`] y [`FaultSource`].
pub trait Source {
    /// Recurrencia Gutenberg-Richter de la fuente.
    fn gr(&self) -> &GutenbergRichter;

    /// Recorre cada par `(peso, distancia_km)` de la distribución de distancia
    /// fuente-sitio a la magnitud `mag`, invocando `f` una vez por par (los
    /// pesos suman 1.0). Es la vía SIN asignación: `f` acumula en el sitio de
    /// llamada en vez de materializar un `Vec`. La diferencia importa donde se
    /// llama en caliente — `fragility` lo invoca por (fuente × bin de magnitud
    /// × activo), decenas de miles de veces sobre zonas de cientos de celdas.
    ///
    /// `mag` existe para las fuentes que escalan el tamaño de ruptura con la
    /// magnitud ([`FaultSource`], vía [`crate::scalerel`]) — [`PointSource`] y
    /// [`AreaSource`] lo ignoran hoy (v1: sin escalamiento M→área para zonas
    /// distribuidas, ver `chile.rs` y `validation/README.md`).
    ///
    /// `f` es `&mut dyn FnMut` (no un genérico) para que el trait siga siendo
    /// objeto-seguro — `hazard_curve` recibe `&[&dyn Source]`.
    fn for_each_distance(&self, site_lon: f64, site_lat: f64, mag: f64, f: &mut dyn FnMut(f64, f64));

    /// Igual que [`for_each_distance`](Self::for_each_distance) pero colecta en
    /// un `Vec` — comodidad para tests y para los llamadores que REUSAN la
    /// distribución (p. ej. `hazard_curve` la precalcula por bin de magnitud y
    /// la reusa en todos los niveles de intensidad). Método provisto sobre
    /// `for_each_distance`; no lo sobrescribas.
    fn distance_distribution(&self, site_lon: f64, site_lat: f64, mag: f64) -> Vec<(f64, f64)> {
        let mut out = Vec::new();
        self.for_each_distance(site_lon, site_lat, mag, &mut |w, r| out.push((w, r)));
        out
    }
}

/// Distancia hipocentral (km), aproximación plana local (válida a escala de
/// zona sismogénica regional, no para redes globales).
fn hypo_km(lon: f64, lat: f64, depth: f64, site_lon: f64, site_lat: f64) -> f64 {
    const R: f64 = 6371.0;
    let lat_m = (lat + site_lat) * 0.5 * std::f64::consts::PI / 180.0;
    let dx = (site_lon - lon) * std::f64::consts::PI / 180.0 * lat_m.cos();
    let dy = (site_lat - lat) * std::f64::consts::PI / 180.0;
    let re = R * (dx * dx + dy * dy).sqrt();
    (re * re + depth * depth).sqrt()
}

/// Fuente puntual (zona simplificada a un punto). `depth` en km.
#[derive(Debug, Clone, Copy)]
pub struct PointSource {
    pub lon: f64,
    pub lat: f64,
    pub depth: f64,
    pub gr: GutenbergRichter,
}

impl Source for PointSource {
    fn gr(&self) -> &GutenbergRichter {
        &self.gr
    }
    fn for_each_distance(&self, site_lon: f64, site_lat: f64, _mag: f64, f: &mut dyn FnMut(f64, f64)) {
        f(1.0, hypo_km(self.lon, self.lat, self.depth, site_lon, site_lat));
    }
}

/// Zona sismogénica areal: polígono (lon, lat, orden arbitrario, se cierra
/// automáticamente) + profundidad representativa + G-R. La sismicidad se
/// asume uniforme en el área (V1: sin distribución en profundidad): se
/// discretiza en una grilla regular de `grid_km` de espaciamiento (celdas
/// fuera del polígono se descartan) y cada celda interior recibe peso
/// igual — el histograma de distancias resultante es la distribución de
/// distancia de la zona.
#[derive(Debug, Clone)]
pub struct AreaSource {
    /// Privado a propósito: junto con `grid_km` determina `grid`, que se
    /// precalcula en el constructor. Si fueran públicos, mutarlos dejaría la
    /// caché obsoleta en silencio.
    vertices: Vec<(f64, f64)>,
    pub depth: f64,
    pub gr: GutenbergRichter,
    grid_km: f64,
    /// Discretización del polígono en celdas interiores, calculada UNA vez al
    /// construir. Es invariante al sitio y a la magnitud, pero
    /// `distance_distribution` se llama por (fuente × bin de magnitud × sitio)
    /// — recalcularla ahí dominaba el tiempo de `fragility` (~72 000 llamadas
    /// para una cartera de 200 activos) y saturaba el ancho de banda de
    /// memoria, limitando el paralelismo a 2.6x en 16 núcleos.
    /// Escalamiento M→área opcional (v2) — ver [`AreaSource::with_scaling`].
    /// `None` (vía [`AreaSource::new`]): distancia hipocentral pura para
    /// toda M, como V1.
    grid: Vec<(f64, f64)>,
    scaling: Option<AreaScaling>,
}

/// Parámetros de escalamiento M→área de una zona — ver
/// [`AreaSource::with_scaling`].
#[derive(Debug, Clone, Copy)]
pub struct AreaScaling {
    pub metric: DistanceMetric,
    pub msr: MagAreaScaling,
    pub max_width_km: f64,
    /// Rumbo real de la zona (grados, azimut desde el norte) — necesario
    /// para reducir SOLO la componente perpendicular al rumbo de la
    /// distancia (ver [`AreaSource::shrunk_hypo_km`]).
    pub strike_deg: f64,
}

impl AreaSource {
    /// Zona sin escalamiento M→área: la distancia de cada celda de grilla es
    /// la misma para toda magnitud (comportamiento V1, correcto para Rhypo —
    /// ver [`with_scaling`](Self::with_scaling) para Rjb/Rrup).
    pub fn new(vertices: Vec<(f64, f64)>, depth: f64, gr: GutenbergRichter, grid_km: f64) -> Self {
        Self::build(vertices, depth, gr, grid_km, None)
    }

    /// Zona con escalamiento M→área (v2): a cada magnitud, la distancia de
    /// cada celda de grilla se reduce por la mitad del ANCHO de la ruptura
    /// (`aspect_ratio`=1.0, real de `ruptAspectRatio` en `ssm.xml` para los
    /// `complexFaultSource` de interfase; ancho recortado a `max_width_km` —
    /// ver más abajo) — una ruptura más grande tiene, en promedio, un borde
    /// más cerca del sitio que su centroide de grilla.
    ///
    /// La reducción se aplica SOLO a la componente de la distancia
    /// PERPENDICULAR al rumbo `strike_deg` de la zona, no a la distancia
    /// horizontal total (isotrópica). Motivo: la grilla de celdas ya reparte
    /// posiciones a lo largo de TODO el rumbo — eso ya cumple el rol del
    /// *floating* de OpenQuake en esa dirección. Reducir isotrópicamente
    /// duplicaba ese efecto (una celda lejana a lo largo del rumbo se
    /// acercaba igual que una celda cercana, cuando un rumbo ancho no acerca
    /// nada en esa dirección — el ancho es perpendicular al rumbo por
    /// definición). Esto sobre-corregía la cola alta de PGA: validado contra
    /// OpenQuake, la versión isotrópica daba ratio 0.43 a 1.0g (antes de
    /// esto: 1.0-1.7x subestimado sin ningún escalamiento) — ver
    /// `validation/README.md`.
    ///
    /// `max_width_km` es el ANCHO sismogénico real de la zona (perpendicular
    /// al rumbo — para las 4 zonas de interfase de Chile, ~184-200 km,
    /// calculado como distancia 3D real entre el borde superior e inferior
    /// de `ssm.xml`, NO estimado del bounding box lon/lat: una zona
    /// alargada y curva como el contacto interplaca tiene un bounding box
    /// dominado por su LARGO, no por su ancho real). Sin este tope, el área
    /// de Strasser extrapolada a M9.6 (~460 000 km²) da un ancho
    /// (aspect_ratio=1.0 → lado ~679 km) mucho mayor que el ancho
    /// sismogénico físico real, sobre-corrigiendo la distancia.
    /// `strike_deg` es el rumbo real de la zona (azimut desde el norte,
    /// promedio ponderado por longitud de los segmentos del borde superior
    /// real de `ssm.xml`).
    ///
    /// La corrección solo aplica a `metric` = [`DistanceMetric::Rjb`] o
    /// [`DistanceMetric::Rrup`] (distancia a la SUPERFICIE de ruptura, que sí
    /// se acerca al crecer el área). [`DistanceMetric::Rhypo`] (Montalva
    /// intraslab) queda SIN corrección a propósito: por definición es
    /// distancia al hipocentro, un punto — crecer el área de ruptura no
    /// acerca el hipocentro al sitio (confirmado contra
    /// `REQUIRES_DISTANCES` de `AbrahamsonEtAl2015SSlab` en
    /// `openquake.hazardlib`, la base de `Montalva17::intraslab`) —
    /// `max_width_km`/`strike_deg` se ignoran en ese caso.
    pub fn with_scaling(
        vertices: Vec<(f64, f64)>,
        depth: f64,
        gr: GutenbergRichter,
        grid_km: f64,
        scaling: AreaScaling,
    ) -> Self {
        Self::build(vertices, depth, gr, grid_km, Some(scaling))
    }

    /// Constructor común: arma la zona y precalcula su grilla.
    fn build(
        vertices: Vec<(f64, f64)>,
        depth: f64,
        gr: GutenbergRichter,
        grid_km: f64,
        scaling: Option<AreaScaling>,
    ) -> Self {
        let mut zone = Self { vertices, depth, gr, grid_km, grid: Vec::new(), scaling };
        zone.grid = zone.compute_grid_points();
        zone
    }

    /// Vértices del polígono (lectura; ver el campo para por qué es privado).
    pub fn vertices(&self) -> &[(f64, f64)] {
        &self.vertices
    }

    /// Espaciamiento de la grilla de discretización, en km.
    pub fn grid_km(&self) -> f64 {
        self.grid_km
    }

    fn bbox(&self) -> (f64, f64, f64, f64) {
        let (mut lon_min, mut lon_max) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut lat_min, mut lat_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for &(lon, lat) in &self.vertices {
            lon_min = lon_min.min(lon);
            lon_max = lon_max.max(lon);
            lat_min = lat_min.min(lat);
            lat_max = lat_max.max(lat);
        }
        (lon_min, lon_max, lat_min, lat_max)
    }

    /// Ray casting (plano lon/lat): `true` si `(lon, lat)` está dentro del
    /// polígono. Aproximación planar — adecuada a escala de zona regional.
    fn contains(&self, lon: f64, lat: f64) -> bool {
        let n = self.vertices.len();
        let mut inside = false;
        let mut j = n - 1;
        for i in 0..n {
            let (xi, yi) = self.vertices[i];
            let (xj, yj) = self.vertices[j];
            if ((yi > lat) != (yj > lat)) && (lon < (xj - xi) * (lat - yi) / (yj - yi) + xi) {
                inside = !inside;
            }
            j = i;
        }
        inside
    }

    /// Centroide simple del polígono (promedio de vértices) — usado como
    /// respaldo cuando la grilla no captura ningún punto interior (polígono
    /// más chico que `grid_km`).
    fn centroid(&self) -> (f64, f64) {
        let n = self.vertices.len() as f64;
        let (slon, slat) = self.vertices.iter().fold((0.0, 0.0), |(ax, ay), &(x, y)| (ax + x, ay + y));
        (slon / n, slat / n)
    }

    /// Discretiza el polígono. Solo se invoca desde [`Self::build`]: el
    /// resultado vive en `self.grid`.
    fn compute_grid_points(&self) -> Vec<(f64, f64)> {
        let (lon_min, lon_max, lat_min, lat_max) = self.bbox();
        let lat_mean = 0.5 * (lat_min + lat_max);
        let dlat = self.grid_km / 111.32;
        let dlon = self.grid_km / (111.32 * lat_mean.to_radians().cos().max(1e-6));
        let mut pts = Vec::new();
        let mut lat = lat_min + 0.5 * dlat;
        while lat < lat_max {
            let mut lon = lon_min + 0.5 * dlon;
            while lon < lon_max {
                if self.contains(lon, lat) {
                    pts.push((lon, lat));
                }
                lon += dlon;
            }
            lat += dlat;
        }
        pts
    }
}

impl AreaSource {
    /// Mitad del ancho de ruptura (`aspect_ratio`=1.0, recortado a
    /// `max_width_km`) a la magnitud `mag`, o 0.0 si esta zona no tiene
    /// escalamiento o su métrica es Rhypo — ver [`AreaSource::with_scaling`].
    fn shrink_radius_km(&self, mag: f64) -> f64 {
        match &self.scaling {
            Some(AreaScaling { metric: DistanceMetric::Rjb | DistanceMetric::Rrup, msr, max_width_km, .. }) => {
                let (_, width) = msr.rupture_dimensions_km(mag, 1.0, f64::MAX, *max_width_km);
                0.5 * width
            }
            Some(AreaScaling { metric: DistanceMetric::Rhypo, .. }) | None => 0.0,
        }
    }

    /// Distancia hipocentral desde `(lon, lat)` al sitio, reduciendo
    /// SOLO la componente horizontal perpendicular al rumbo `strike_deg`
    /// en `radius_km` (piso en 0; la componente a lo largo del rumbo y la
    /// profundidad `depth` quedan fijas — ver
    /// [`with_scaling`](Self::with_scaling) para el motivo).
    fn shrunk_hypo_km(&self, lon: f64, lat: f64, site_lon: f64, site_lat: f64, radius_km: f64, strike_deg: f64) -> f64 {
        if radius_km <= 0.0 {
            return hypo_km(lon, lat, self.depth, site_lon, site_lat);
        }
        const KM_PER_DEG_LAT: f64 = 111.32;
        let lat_mean = 0.5 * (lat + site_lat);
        let dx = (site_lon - lon) * KM_PER_DEG_LAT * lat_mean.to_radians().cos().max(1e-6);
        let dy = (site_lat - lat) * KM_PER_DEG_LAT;
        let sk = strike_deg.to_radians();
        let along = dx * sk.sin() + dy * sk.cos();
        let perp = dx * sk.cos() - dy * sk.sin();
        let perp_shrunk = (perp.abs() - radius_km).max(0.0);
        let horiz = (along * along + perp_shrunk * perp_shrunk).sqrt();
        (horiz * horiz + self.depth * self.depth).sqrt()
    }
}

impl Source for AreaSource {
    fn gr(&self) -> &GutenbergRichter {
        &self.gr
    }
    fn for_each_distance(&self, site_lon: f64, site_lat: f64, mag: f64, f: &mut dyn FnMut(f64, f64)) {
        let radius_km = self.shrink_radius_km(mag);
        let strike_deg = self.scaling.map_or(0.0, |s| s.strike_deg);
        if self.grid.is_empty() {
            let (clon, clat) = self.centroid();
            f(1.0, self.shrunk_hypo_km(clon, clat, site_lon, site_lat, radius_km, strike_deg));
            return;
        }
        let w = 1.0 / self.grid.len() as f64;
        for &(lon, lat) in &self.grid {
            f(w, self.shrunk_hypo_km(lon, lat, site_lon, site_lat, radius_km, strike_deg));
        }
    }
}

/// Falla con geometría real (traza/rumbo/manteo de
/// `tremor_core::distance::Rupture`), pero tamaño de ruptura DEPENDIENTE de
/// M (v2): `rupture` describe el plano COMPLETO real (largo/ancho máximos de
/// la falla mapeada); a cada magnitud, [`MagAreaScaling::rupture_dimensions_km`]
/// da el tamaño real de esa ruptura (recortado al plano completo si el área
/// lo excede) y se flota a lo largo del rumbo dentro del largo real de la
/// falla (`N_FLOAT` posiciones equiespaciadas, peso igual). Simplificación
/// respecto de OpenQuake: no flota en la dirección de manteo (solo a lo largo
/// del rumbo) — ver `validation/README.md` para el efecto medido de esta
/// familia de aproximaciones.
#[derive(Debug, Clone, Copy)]
pub struct FaultSource {
    /// Geometría del plano de falla COMPLETO (largo/ancho = tamaño máximo
    /// real de la falla mapeada, no de una ruptura particular).
    pub rupture: Rupture,
    pub gr: GutenbergRichter,
    /// Métrica de distancia que exige la GMPE elegida (Rjb para BSSA14, Rrup
    /// para ASK14/Montalva interfase). `Rhypo` se aproxima con Rrup — Montalva
    /// intraslab normalmente se modela como zona areal profunda, no como
    /// falla discreta.
    pub metric: DistanceMetric,
    /// Relación de escalamiento M→área de la ruptura (Wells & Coppersmith
    /// para corteza).
    pub msr: MagAreaScaling,
    /// Razón largo/ancho de la ruptura (de `ruptAspectRatio` en el modelo de
    /// fuente real; 1.5 para las 113 fallas corticales de Chile).
    pub rupture_aspect_ratio: f64,
}

/// Cantidad de posiciones al flotar la ruptura a lo largo del rumbo dentro
/// del largo real de la falla (impar, incluye el centro exacto).
const N_FLOAT: usize = 7;

/// Desplaza `(lon, lat)` `dist_km` a lo largo del rumbo `strike_deg` (grados,
/// azimut desde el norte, horario) — misma aproximación plana local que
/// [`hypo_km`]/[`AreaSource`].
fn shift_along_strike(lon: f64, lat: f64, strike_deg: f64, dist_km: f64) -> (f64, f64) {
    const KM_PER_DEG_LAT: f64 = 111.32;
    let sk = strike_deg.to_radians();
    let dlat = dist_km * sk.cos() / KM_PER_DEG_LAT;
    let dlon = dist_km * sk.sin() / (KM_PER_DEG_LAT * lat.to_radians().cos().max(1e-6));
    (lon + dlon, lat + dlat)
}

impl Source for FaultSource {
    fn gr(&self) -> &GutenbergRichter {
        &self.gr
    }
    fn for_each_distance(&self, site_lon: f64, site_lat: f64, mag: f64, f: &mut dyn FnMut(f64, f64)) {
        let (len, width) = self.msr.rupture_dimensions_km(
            mag,
            self.rupture_aspect_ratio,
            self.rupture.length_km,
            self.rupture.width_km,
        );
        let slack = self.rupture.length_km - len;
        let s = TremorSite::new(site_lon, site_lat, 0.0);
        let dist_at = |offset_km: f64| {
            let (lon, lat) =
                shift_along_strike(self.rupture.top_center_lon, self.rupture.top_center_lat, self.rupture.strike_deg, offset_km);
            let r = Rupture {
                top_center_lon: lon,
                top_center_lat: lat,
                strike_deg: self.rupture.strike_deg,
                dip_deg: self.rupture.dip_deg,
                length_km: len,
                width_km: width,
                ztor_km: self.rupture.ztor_km,
            };
            match self.metric {
                DistanceMetric::Rjb => r.rjb(&s),
                DistanceMetric::Rrup | DistanceMetric::Rhypo => r.rrup(&s),
            }
        };
        if slack <= 1e-6 {
            f(1.0, dist_at(0.0));
            return;
        }
        let w = 1.0 / N_FLOAT as f64;
        for i in 0..N_FLOAT {
            let offset = -0.5 * slack + slack * (i as f64) / (N_FLOAT as f64 - 1.0);
            f(w, dist_at(offset));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tremor_core::gmpe::FaultMechanism;

    fn gr() -> GutenbergRichter {
        GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 8.0 }
    }

    #[test]
    fn point_source_weight_is_one() {
        let src = PointSource { lon: -71.0, lat: -33.0, depth: 30.0, gr: gr() };
        let d = src.distance_distribution(-71.2, -33.0, 6.0);
        assert_eq!(d.len(), 1);
        assert!((d[0].0 - 1.0).abs() < 1e-12);
        assert!(d[0].1 > 0.0);
    }

    #[test]
    fn area_source_weights_sum_to_one() {
        // Cuadrado ~1° x 1° alrededor de (-71,-33), grilla de 20 km.
        let square = vec![(-71.5, -33.5), (-70.5, -33.5), (-70.5, -32.5), (-71.5, -32.5)];
        let src = AreaSource::new(square, 20.0, gr(), 20.0);
        let d = src.distance_distribution(-71.0, -33.0, 6.0);
        assert!(d.len() > 10, "grilla demasiado gruesa: {} puntos", d.len());
        let total_w: f64 = d.iter().map(|(w, _)| w).sum();
        assert!((total_w - 1.0).abs() < 1e-9, "pesos suman {total_w}");
        assert!(d.iter().all(|&(_, r)| r > 0.0));
    }

    #[test]
    fn area_source_falls_back_to_centroid_when_grid_too_coarse() {
        // Polígono más chico que la grilla: ningún punto de la grilla cae
        // dentro, debe caer al respaldo del centroide (peso 1.0, no vacío).
        let tiny = vec![(-71.001, -33.001), (-70.999, -33.001), (-70.999, -32.999), (-71.001, -32.999)];
        let src = AreaSource::new(tiny, 10.0, gr(), 50.0);
        let d = src.distance_distribution(-71.5, -33.5, 6.0);
        assert_eq!(d.len(), 1);
        assert!((d[0].0 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn area_source_new_ignores_magnitude() {
        // Sin with_scaling: misma distancia para cualquier M (comportamiento V1).
        let square = vec![(-71.5, -33.5), (-70.5, -33.5), (-70.5, -32.5), (-71.5, -32.5)];
        let src = AreaSource::new(square, 20.0, gr(), 20.0);
        let low = src.distance_distribution(-71.0, -33.0, 5.0);
        let high = src.distance_distribution(-71.0, -33.0, 9.0);
        assert_eq!(low, high, "sin escalamiento, la distancia no deberia depender de M");
    }

    #[test]
    fn area_source_rrup_scaling_shrinks_distance_with_magnitude() {
        // Sitio lejos del poligono (para que el radio de disco no sature a 0
        // en ninguna magnitud) -- Rrup/Rjb: la distancia debe DECRECER con M.
        let square = vec![(-71.5, -33.5), (-70.5, -33.5), (-70.5, -32.5), (-71.5, -32.5)];
        let src = AreaSource::with_scaling(
            square, 20.0, gr(), 20.0,
            AreaScaling { metric: DistanceMetric::Rrup, msr: MagAreaScaling::StrasserInterface, max_width_km: 190.0, strike_deg: 0.0 },
        );
        let far_site = (-75.0, -33.0);
        let d_small = src.distance_distribution(far_site.0, far_site.1, 6.5);
        let d_large = src.distance_distribution(far_site.0, far_site.1, 9.0);
        let mean = |d: &[(f64, f64)]| -> f64 {
            d.iter().map(|&(w, r)| w * r).sum()
        };
        assert!(
            mean(&d_large) < mean(&d_small),
            "M grande deberia dar distancia media menor: M6.5={} M9.0={}",
            mean(&d_small),
            mean(&d_large)
        );
    }

    #[test]
    fn area_source_rrup_scaling_only_shrinks_perpendicular_component() {
        // Rumbo 0 (norte-sur): la reduccion NO deberia achicar la distancia
        // a un sitio ubicado A LO LARGO del rumbo (misma longitud, muy al
        // norte -- la grilla ya reparte posiciones ahi), pero SI deberia
        // achicarla a un sitio en la direccion PERPENDICULAR (misma latitud,
        // al oeste).
        let square = vec![(-71.5, -33.5), (-70.5, -33.5), (-70.5, -32.5), (-71.5, -32.5)];
        let src_scaled = AreaSource::with_scaling(
            square.clone(), 20.0, gr(), 20.0,
            AreaScaling { metric: DistanceMetric::Rrup, msr: MagAreaScaling::StrasserInterface, max_width_km: 190.0, strike_deg: 0.0 },
        );
        let src_plain = AreaSource::new(square, 20.0, gr(), 20.0);

        let mean = |d: &[(f64, f64)]| -> f64 { d.iter().map(|&(w, r)| w * r).sum() };

        let along_site = (-71.0, -40.0); // muy al sur, misma longitud aprox.
        let plain_along = mean(&src_plain.distance_distribution(along_site.0, along_site.1, 9.6));
        let scaled_along = mean(&src_scaled.distance_distribution(along_site.0, along_site.1, 9.6));
        let reduction_along = plain_along - scaled_along;

        let perp_site = (-78.0, -33.0); // muy al oeste, misma latitud aprox.
        let plain_perp = mean(&src_plain.distance_distribution(perp_site.0, perp_site.1, 9.6));
        let scaled_perp = mean(&src_scaled.distance_distribution(perp_site.0, perp_site.1, 9.6));
        let reduction_perp = plain_perp - scaled_perp;

        assert!(
            reduction_perp > reduction_along + 1.0,
            "la reduccion perpendicular ({reduction_perp}) deberia ser mayor que la reduccion a lo largo del rumbo ({reduction_along})"
        );
        assert!(reduction_along < 1.0, "a lo largo del rumbo casi no deberia reducirse: {reduction_along}");
    }

    #[test]
    fn area_source_rrup_scaling_caps_width_at_max_width_km() {
        // A M9.6 el area de Strasser (~460000 km2, lado ~679 km con
        // aspect_ratio=1) excede largamente cualquier max_width_km real --
        // el radio de achique nunca debe superar max_width_km/2.
        let square = vec![(-71.5, -33.5), (-70.5, -33.5), (-70.5, -32.5), (-71.5, -32.5)];
        let max_width_km = 190.0;
        let src = AreaSource::with_scaling(
            square, 20.0, gr(), 20.0,
            AreaScaling { metric: DistanceMetric::Rrup, msr: MagAreaScaling::StrasserInterface, max_width_km, strike_deg: 0.0 },
        );
        let radius = src.shrink_radius_km(9.6);
        assert!(
            radius <= 0.5 * max_width_km + 1e-9,
            "radio {radius} deberia estar acotado por max_width_km/2={}",
            0.5 * max_width_km
        );
    }

    #[test]
    fn area_source_rhypo_scaling_ignores_magnitude() {
        // Rhypo (Montalva intraslab): distancia al hipocentro, no debe
        // depender del area de ruptura -- igual con o sin with_scaling.
        let square = vec![(-71.5, -33.5), (-70.5, -33.5), (-70.5, -32.5), (-71.5, -32.5)];
        let src = AreaSource::with_scaling(
            square, 20.0, gr(), 20.0,
            AreaScaling { metric: DistanceMetric::Rhypo, msr: MagAreaScaling::StrasserIntraslab, max_width_km: 190.0, strike_deg: 0.0 },
        );
        let low = src.distance_distribution(-75.0, -33.0, 5.5);
        let high = src.distance_distribution(-75.0, -33.0, 8.5);
        assert_eq!(low, high, "Rhypo no deberia cambiar con M");
    }

    #[test]
    fn fault_source_uses_rupture_geometry() {
        use tremor_core::Event;
        let e = Event::new(-71.0, -33.0, 10.0, 7.0);
        let rupture = Rupture::from_hypocenter(&e, 0.0, 90.0, 60.0, 20.0);
        let msr = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::Unspecified };
        let src = FaultSource { rupture, gr: gr(), metric: DistanceMetric::Rjb, msr, rupture_aspect_ratio: 3.0 };
        // M8.0: área WC1994 (≈6166 km²) excede el plano de 60x20=1200 km²,
        // así que la ruptura satura al plano completo (sin flotar) — mismo
        // comportamiento que antes de v2 para este caso.
        let d = src.distance_distribution(-71.0, -33.1, 8.0);
        assert_eq!(d.len(), 1);
        assert!((d[0].0 - 1.0).abs() < 1e-12);
        assert!(d[0].1 < 5.0, "sitio sobre la traza debería tener Rjb chico: {}", d[0].1);
    }

    #[test]
    fn fault_source_floats_smaller_ruptures_along_strike() {
        use tremor_core::Event;
        let e = Event::new(-71.0, -33.0, 10.0, 7.0);
        let rupture = Rupture::from_hypocenter(&e, 0.0, 90.0, 200.0, 20.0);
        let msr = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::StrikeSlip };
        let src = FaultSource { rupture, gr: gr(), metric: DistanceMetric::Rjb, msr, rupture_aspect_ratio: 1.5 };
        // M5.5: área WC1994 rumbo ≈ 10^(-3.42+0.9*5.5) ≈ 24.8 km² << 200*20,
        // la ruptura queda chica -> debe flotar en N_FLOAT posiciones.
        let d = src.distance_distribution(-71.0, -33.0, 5.5);
        assert_eq!(d.len(), N_FLOAT);
        let total_w: f64 = d.iter().map(|(w, _)| w).sum();
        assert!((total_w - 1.0).abs() < 1e-9, "pesos suman {total_w}");
        // Las distancias deben variar entre posiciones (no todas iguales).
        let all_same = d.windows(2).all(|w| (w[0].1 - w[1].1).abs() < 1e-9);
        assert!(!all_same, "las posiciones flotantes deberian dar distancias distintas: {d:?}");
    }

    #[test]
    fn fault_source_large_mag_saturates_to_full_plane() {
        use tremor_core::Event;
        let e = Event::new(-71.0, -33.0, 10.0, 7.0);
        let rupture = Rupture::from_hypocenter(&e, 0.0, 90.0, 60.0, 20.0);
        let msr = MagAreaScaling::WellsCoppersmith1994 { mechanism: FaultMechanism::Unspecified };
        let src = FaultSource { rupture, gr: gr(), metric: DistanceMetric::Rjb, msr, rupture_aspect_ratio: 3.0 };
        let d = src.distance_distribution(-71.0, -33.1, 9.0);
        assert_eq!(d.len(), 1, "area a M9 deberia saturar al plano completo, sin flotar");
    }
}
