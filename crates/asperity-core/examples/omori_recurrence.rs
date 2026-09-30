//! Cadena omori → asperity end-to-end con un catálogo REAL: reestima la
//! recurrencia G-R de la interfase de subducción del norte de Chile (Segmento
//! 4 SARA, Arica/Iquique) desde el catálogo instrumental de ComCat, y la
//! compara —recurrencia y peligro— contra los a/b PUBLICADOS del modelo SARA
//! que asperity usa por defecto.
//!
//! Pipeline: CSV ComCat → `omori::Catalog` → declustering de Reasenberg
//! (Poisson: la integral de peligro lo exige) → `omori::completeness` (Mc) →
//! `GutenbergRichter::from_catalog` (b de Tinti-Mulargia + a anualizada) →
//! `hazard_curve` con la geometría real de la zona.
//!
//! ⚠ Caveats honestos (esto ACTIVA la capacidad y la demuestra, no pretende
//! reemplazar el modelo experto SARA):
//! - Clasificación por PROFUNDIDAD (≤55 km en el fetch): mezcla interfase +
//!   corteza somera + intraslab poco profundo. Sin mecanismo focal no hay
//!   separación limpia → la tasa observada incluye más que la interfase pura,
//!   así que se espera que SUPERE la tasa interfase-only de SARA.
//! - `m_max` no viene del catálogo (juicio experto): se toma el de SARA (8.8).
//!
//! Correr: `python3 validation/fetch_catalog_nchile.py` primero, luego
//! `cargo run --release -p asperity-core --example omori_recurrence`.

use asperity_core::chile::interface_zones;
use asperity_core::hazard::{hazard_curve, level_at_return_period};
use asperity_core::recurrence::GutenbergRichter;
use asperity_core::source::Source;
use omori_core::catalog::{Catalog, Event};
use omori_core::completeness::mc_maxc;
use omori_core::decluster::{reasenberg, ReasenbergParams};
use std::fs;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::Im;

/// Ventana de observación del catálogo (fetch 1990-01-01 → 2025-01-01). Es el
/// lapso que anualiza la tasa — NO el span de los eventos observados (que
/// arranca en el primer sismo, no en t=0).
const DURATION_YEARS: f64 = 35.0;
const DM: f64 = 0.1;
const CSV: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../validation/data/nchile_interface.csv");

fn parse_catalog(text: &str) -> Catalog {
    let mut ev = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("time") {
            continue;
        }
        let c: Vec<&str> = line.split(',').collect();
        if c.len() < 5 {
            continue;
        }
        if let (Ok(t), Ok(lon), Ok(lat), Ok(dep), Ok(mag)) =
            (c[0].parse(), c[1].parse(), c[2].parse(), c[3].parse(), c[4].parse())
        {
            ev.push(Event::new(t, lon, lat, dep, mag));
        }
    }
    Catalog::new(ev)
}

fn main() {
    let text = match fs::read_to_string(CSV) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("No pude leer {CSV}: {e}\nCorré antes: python3 validation/fetch_catalog_nchile.py");
            std::process::exit(1);
        }
    };
    let cat = parse_catalog(&text);
    println!("Catálogo N Chile (ComCat, depth≤55km, 1990-2025): {} eventos", cat.len());

    // 1) Declustering (Poisson) — Reasenberg, defaults del port de cluster2000x.
    let out = reasenberg(&cat, &ReasenbergParams::default());
    let bg = out.background();
    println!("Declustering Reasenberg: {} de fondo ({} réplicas removidas)", bg.len(), cat.len() - bg.len());

    // 2) Completitud sobre el catálogo de fondo.
    let mc = mc_maxc(&bg, DM, 0.2).expect("Mc estimable");
    println!("Mc (MAXC+0.2) sobre el fondo: {mc:.2}");

    // 3) Recurrencia G-R desde el catálogo (b Tinti-Mulargia + a anualizada).
    let cat_gr = GutenbergRichter::from_catalog(&bg, mc, DM, 8.8, DURATION_YEARS)
        .expect("ajuste G-R del catálogo de fondo");

    // Referencia: Segmento 4 "Extremo Norte" del modelo SARA (índice 3).
    let sara_zone = interface_zones().into_iter().nth(3).expect("4 zonas de interfase");
    let sara_gr = *sara_zone.gr();

    println!("\n=== Recurrencia: catálogo (omori→asperity)  vs  SARA publicado ===");
    println!("{:22} {:>12} {:>12}", "", "catálogo", "SARA Seg.4");
    println!("{:22} {:>12.3} {:>12.3}", "b-value", cat_gr.b, sara_gr.b);
    println!("{:22} {:>12.2} {:>12.2}", "m_min (Mc / mmin)", cat_gr.m_min, sara_gr.m_min);
    // Tasa anual λ(≥M) = 10^(a − bM), comparada a varias M (extrapolando la
    // G-R del catálogo hacia arriba con su propio b).
    for m in [5.0, 6.0, 6.5, 7.0, 8.0] {
        let lam_cat = 10f64.powf(cat_gr.a - cat_gr.b * m);
        let lam_sara = 10f64.powf(sara_gr.a - sara_gr.b * m);
        let rt = |x: f64| if x > 0.0 { format!("{:.0} a", 1.0 / x) } else { "∞".into() };
        println!(
            "λ(≥{m:.1})  {:>12.4} {:>12.4}   (T: {} vs {})",
            lam_cat, lam_sara, rt(lam_cat), rt(lam_sara)
        );
    }
    println!("(recordatorio: la tasa del catálogo incluye interfase+corteza+intraslab somero;\n SARA es interfase pura → se espera catálogo ≥ SARA)");

    // 4) Peligro: misma geometría de zona (Segmento 4), dos recurrencias.
    //    Se compara el PGA a periodos de retorno de diseño en un sitio costero
    //    (Iquique). GMPE Montalva17 interfase (la que usa asperity para interfase).
    let site = (-70.14, -20.21, 600.0); // Iquique, vs30 nominal
    let levels: Vec<f64> = (1..=60).map(|i| 0.025 * i as f64).collect(); // 0.025..1.5 g
    let mut zone_cat = interface_zones().into_iter().nth(3).unwrap();
    zone_cat.gr = GutenbergRichter { a: cat_gr.a, b: cat_gr.b, m_min: 6.5, m_max: 8.8 }; // mismo rango M que SARA
    let gmpe = Montalva17::interface();
    let curve_sara = hazard_curve(&gmpe, &[&sara_zone as &dyn Source], site, Im::Pga, &levels, DM);
    let curve_cat = hazard_curve(&gmpe, &[&zone_cat as &dyn Source], site, Im::Pga, &levels, DM);

    println!("\n=== Peligro en Iquique (Segmento 4, misma geometría, GMPE Montalva17 interfase) ===");
    println!("{:>10} {:>14} {:>14} {:>8}", "T ret. (a)", "PGA catálogo", "PGA SARA", "ratio");
    for &t in &[475.0, 975.0, 2475.0] {
        let pga_cat = level_at_return_period(&levels, &curve_cat, t);
        let pga_sara = level_at_return_period(&levels, &curve_sara, t);
        match (pga_cat, pga_sara) {
            (Some(pc), Some(ps)) => {
                println!("{t:>10.0} {pc:>13.3}g {ps:>13.3}g {:>8.2}", pc / ps)
            }
            _ => println!("{t:>10.0} {:>14} {:>14}", "—", "—"),
        }
    }
}
