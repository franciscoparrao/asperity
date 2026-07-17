//! CLI de asperity.
//!
//! Dos modos:
//! - `asperity <src_lon> <src_lat> <depth> <a> <b> <mmin> <mmax> <site_lon> <site_lat> <vs30>`:
//!   fuente puntual genérica (GMPE BSSA14).
//! - `asperity chile <site_lon> <site_lat> <vs30>`: curva de peligro combinada
//!   con la zonación REAL de Chile (`asperity_core::chile`) — 113 fallas
//!   corticales (BSSA14) + 4 zonas de interfase + 20 sub-zonas intraslab (4
//!   zonas × 5 bandas de profundidad real, Montalva et al. 2017), sumadas vía
//!   `hazard::sum_curves`.
//!
//! V1: zonas areales y fallas genéricas (`asperity_core::source::{AreaSource,
//! FaultSource}`) se usan desde la librería, sin exponer todavía su geometría
//! por CLI fuera del modo `chile`.

use asperity_core::chile;
use asperity_core::gmpe::bssa14::Bssa14;
use asperity_core::gmpe::Im;
use asperity_core::hazard;
use asperity_core::{GutenbergRichter, PointSource, Source};
use std::env;
use std::process::ExitCode;

const LEVELS: [f64; 7] = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];

fn main() -> ExitCode {
    let a: Vec<String> = env::args().collect();
    if a.len() >= 2 && a[1] == "chile" {
        return run_chile(&a);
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
