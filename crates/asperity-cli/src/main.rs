//! CLI de asperity.
//!
//! Tres modos:
//! - `asperity <src_lon> <src_lat> <depth> <a> <b> <mmin> <mmax> <site_lon> <site_lat> <vs30>`:
//!   fuente puntual genérica (GMPE BSSA14).
//! - `asperity chile <site_lon> <site_lat> <vs30>`: curva de peligro combinada
//!   con la zonación REAL de Chile (`asperity_core::chile`) — 113 fallas
//!   corticales (BSSA14) + 4 zonas de interfase + 20 sub-zonas intraslab (4
//!   zonas × 5 bandas de profundidad real, Montalva et al. 2017), sumadas vía
//!   `hazard::sum_curves`.
//! - `asperity map <min_lon> <min_lat> <max_lon> <max_lat> <res_deg> <return_years> <vs30> <salida.tif>`:
//!   mapa de peligro (último ítem del scope V1, ver `CLAUDE.md`) — grilla
//!   regular de sitios sobre la zonación real de Chile, invierte la curva de
//!   cada celda al nivel de PGA del período de retorno pedido
//!   (`hazard::level_at_return_period`) y escribe un GeoTIFF real (EPSG:4326,
//!   sin GDAL) vía `surtgis-core` — mismo patrón de path-dep que
//!   `tremor vs30` en `tremor-cli`.
//!
//! V1: zonas areales y fallas genéricas (`asperity_core::source::{AreaSource,
//! FaultSource}`) se usan desde la librería, sin exponer todavía su geometría
//! por CLI fuera de los modos `chile`/`map`.

use asperity_core::chile;
use asperity_core::gmpe::bssa14::Bssa14;
use asperity_core::gmpe::Im;
use asperity_core::hazard;
use asperity_core::{GutenbergRichter, PointSource, Source};
use std::env;
use std::process::ExitCode;
use surtgis_core::crs::CRS;
use surtgis_core::io::write_geotiff;
use surtgis_core::raster::GeoTransform;
use surtgis_core::Raster;

const LEVELS: [f64; 7] = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];

/// Niveles de PGA para `map`: más finos que [`LEVELS`] (log-espaciados,
/// 0.005-3.0g) porque `hazard::level_at_return_period` interpola en log-log
/// entre puntos consecutivos de la curva — una grilla fina da mejor
/// precisión al invertir a un período de retorno arbitrario.
fn map_levels() -> Vec<f64> {
    const N: usize = 15;
    let (lo, hi) = (0.005_f64, 3.0_f64);
    (0..N)
        .map(|i| (lo.ln() + (hi.ln() - lo.ln()) * i as f64 / (N - 1) as f64).exp())
        .collect()
}

fn main() -> ExitCode {
    let a: Vec<String> = env::args().collect();
    if a.len() >= 2 && a[1] == "chile" {
        return run_chile(&a);
    }
    if a.len() >= 2 && a[1] == "map" {
        return run_map(&a);
    }
    run_point_source(&a)
}

fn run_chile(a: &[String]) -> ExitCode {
    if a.len() < 5 {
        eprintln!("Uso: asperity chile <site_lon> <site_lat> <vs30>");
        return ExitCode::from(2);
    }
    let p: Option<Vec<f64>> = a[2..5].iter().map(|x| x.parse::<f64>().ok()).collect();
    let p = match p {
        Some(v) => v,
        None => {
            eprintln!("Error: site_lon, site_lat y vs30 deben ser números.");
            return ExitCode::from(2);
        }
    };
    let site = (p[0], p[1], p[2]);
    let curve = chile::chile_hazard_curve(site, Im::Pga, &LEVELS, 0.1);

    println!("asperity — zonación real de Chile (GEM SARA v1.0, CC BY-SA 4.0)");
    println!(
        "sitio ({:.2},{:.2}) vs30={:.0} m/s — 113 fallas corticales (BSSA14) + \
         4 zonas interfase + 20 sub-zonas intraslab (Montalva et al. 2017)",
        site.0, site.1, site.2
    );
    println!("{:>10} {:>16} {:>16}", "PGA(g)", "λ(exced)/año", "T retorno(años)");
    for (y, rate) in LEVELS.iter().zip(&curve) {
        println!("{:>10.2} {:>16.3e} {:>16.0}", y, rate, hazard::return_period(*rate));
    }
    ExitCode::SUCCESS
}

fn run_map(a: &[String]) -> ExitCode {
    if a.len() < 10 {
        eprintln!(
            "Uso: asperity map <min_lon> <min_lat> <max_lon> <max_lat> <res_deg> \
             <return_years> <vs30> <salida.tif>"
        );
        return ExitCode::from(2);
    }
    let p: Option<Vec<f64>> = a[2..9].iter().map(|x| x.parse::<f64>().ok()).collect();
    let p = match p {
        Some(v) => v,
        None => {
            eprintln!("Error: min_lon, min_lat, max_lon, max_lat, res_deg, return_years y vs30 deben ser números.");
            return ExitCode::from(2);
        }
    };
    let (min_lon, min_lat, max_lon, max_lat, res_deg, return_years, vs30) = (p[0], p[1], p[2], p[3], p[4], p[5], p[6]);
    let out_path = &a[9];
    if res_deg <= 0.0 || max_lon <= min_lon || max_lat <= min_lat {
        eprintln!("Error: res_deg debe ser > 0 y max_lon/max_lat deben ser mayores que min_lon/min_lat.");
        return ExitCode::from(2);
    }

    // Resta un épsilon relativo antes de `ceil` -- sin esto, un cociente
    // "exacto" (p. ej. bbox=0.4/res=0.2=2.0) puede caer en 2.0000000000000004
    // por redondeo de punto flotante y agregar una fila/columna extra de
    // más (confirmado con -71.0/-70.6/0.2 -> 3 en vez de 2).
    let cols = ((max_lon - min_lon) / res_deg - 1e-9).ceil().max(1.0) as usize;
    let rows = ((max_lat - min_lat) / res_deg - 1e-9).ceil().max(1.0) as usize;

    // Sitio = centro de celda; fila 0 = borde norte (norte-arriba, igual
    // convención que `GeoTransform` con pixel_height negativo).
    let sites: Vec<(f64, f64, f64)> = (0..rows)
        .flat_map(|row| {
            (0..cols).map(move |col| {
                let lon = min_lon + (col as f64 + 0.5) * res_deg;
                let lat = max_lat - (row as f64 + 0.5) * res_deg;
                (lon, lat, vs30)
            })
        })
        .collect();

    println!("asperity map — {rows}x{cols} celdas ({} sitios), T={return_years} años, vs30={vs30:.0} m/s", sites.len());
    println!("calculando curvas de peligro (zonación real de Chile)...");
    let levels = map_levels();
    let curves = chile::chile_hazard_curve_batch(&sites, Im::Pga, &levels, 0.1);

    let nodata = f32::NAN;
    let mut raster: Raster<f32> = Raster::filled(rows, cols, nodata);
    raster.set_nodata(Some(nodata));
    raster.set_transform(GeoTransform::new(min_lon, max_lat, res_deg, -res_deg));
    raster.set_crs(Some(CRS::from_epsg(4326)));

    let mut covered = 0usize;
    for (i, curve) in curves.iter().enumerate() {
        let row = i / cols;
        let col = i % cols;
        if let Some(level) = hazard::level_at_return_period(&levels, curve, return_years) {
            raster.set(row, col, level as f32).expect("indice de celda dentro de la grilla");
            covered += 1;
        }
    }

    if let Err(e) = write_geotiff(&raster, out_path, None) {
        eprintln!("Error escribiendo {out_path}: {e}");
        return ExitCode::from(1);
    }
    println!(
        "Mapa de peligro escrito en {out_path} ({rows}x{cols}, {covered}/{} celdas dentro del rango de retorno)",
        rows * cols
    );
    ExitCode::SUCCESS
}

fn run_point_source(a: &[String]) -> ExitCode {
    if a.len() < 11 {
        eprintln!(
            "Uso: asperity <src_lon> <src_lat> <depth> <a> <b> <mmin> <mmax> <site_lon> <site_lat> <vs30>"
        );
        eprintln!("     asperity chile <site_lon> <site_lat> <vs30>");
        return ExitCode::from(2);
    }
    let p: Option<Vec<f64>> = a[1..11].iter().map(|x| x.parse::<f64>().ok()).collect();
    let p = match p {
        Some(v) => v,
        None => {
            eprintln!("Error: todos los argumentos deben ser números.");
            return ExitCode::from(2);
        }
    };
    let source = PointSource {
        lon: p[0],
        lat: p[1],
        depth: p[2],
        gr: GutenbergRichter { a: p[3], b: p[4], m_min: p[5], m_max: p[6] },
    };
    let site = (p[7], p[8], p[9]);
    let sources: Vec<&dyn Source> = vec![&source];
    let curve = hazard::hazard_curve(&Bssa14::default(), &sources, site, Im::Pga, &LEVELS, 0.1);

    println!("asperity — curva de peligro (Cornell-McGuire, GMPE BSSA14 de tremor)");
    println!(
        "fuente: M[{:.1},{:.1}] b={:.2} ν={:.3}/año @ ({:.2},{:.2}) prof {:.0} km",
        source.gr.m_min,
        source.gr.m_max,
        source.gr.b,
        source.gr.total_rate(),
        source.lon,
        source.lat,
        source.depth
    );
    println!("{:>10} {:>16} {:>16}", "PGA(g)", "λ(exced)/año", "T retorno(años)");
    for (y, rate) in LEVELS.iter().zip(&curve) {
        println!("{:>10.2} {:>16.3e} {:>16.0}", y, rate, hazard::return_period(*rate));
    }
    ExitCode::SUCCESS
}
