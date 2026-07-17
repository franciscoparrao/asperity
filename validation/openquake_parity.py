#!/usr/bin/env python3
"""Paridad de `asperity` (curva de peligro completa de Chile) contra OpenQuake
hazardlib, para un sitio en Santiago.

A diferencia de `reference/gmpe_reference.py` (paridad puntual de GMPEs, ya
validada en `tremor` a 1e-8), este script valida el PIPELINE completo: la
integral de Cornell-McGuire de `asperity` sobre las 25 401 fuentes sísmicas
REALES de Chile (`data/ssm_chile.xml`, ver `reference/filter_ssm_chile.py`)
contra el cálculo nativo de `openquake.hazardlib` sobre las MISMAS fuentes.

Requiere el venv con hazardlib (ver `README.md` para instalarlo) y el binario
`asperity-cli` compilado (`cargo build -p asperity-cli`).

Uso:
    source <venv-con-hazardlib>/bin/activate
    python3 validation/openquake_parity.py [--skip-intraslab]

`--skip-intraslab` corre solo crustal + interfase (~30 s) — la contribución
intraslab completa (25 284 `pointSource`) toma ~5 minutos porque hazardlib
genera y evalúa cada celda individualmente (asperity la agrega en 4 zonas).
"""
import argparse
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
SSM_CHILE = HERE / "data" / "ssm_chile.xml"

SANTIAGO = (-70.65, -33.45, 500.0)  # (lon, lat, vs30)
LEVELS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0]
INVESTIGATION_TIME = 1.0  # anos -- para poder invertir poe -> tasa anual


def poe_to_rate(poe):
    """Invierte la probabilidad de excedencia de OpenQuake (proceso de Poisson,
    investigation_time=1 ano) a tasa anual -- lo que `asperity` reporta
    directamente (nunca convierte a probabilidad)."""
    return [-math.log(1.0 - p) for p in poe]


def load_sources():
    from openquake.hazardlib import nrml, sourceconverter

    conv = sourceconverter.SourceConverter(
        investigation_time=INVESTIGATION_TIME,
        rupture_mesh_spacing=10.0,
        complex_fault_mesh_spacing=20.0,
        width_of_mfd_bin=0.1,
    )
    t0 = time.time()
    sm = nrml.to_python(str(SSM_CHILE), conv)
    groups = {g.trt: g for g in sm}
    print(f"[oq] {SSM_CHILE.name} parseado en {time.time()-t0:.1f}s: "
          + ", ".join(f"{trt}={len(g)}" for trt, g in groups.items()))
    return groups


def oq_curve(groups, trts, gsim_by_trt, label):
    from openquake.hazardlib.calc.hazard_curve import calc_hazard_curves
    from openquake.hazardlib.geo import Point
    from openquake.hazardlib.site import Site, SiteCollection

    site = Site(Point(*SANTIAGO[:2]), vs30=SANTIAGO[2])
    sitecol = SiteCollection([site])
    imtls = {"PGA": LEVELS}
    sel_groups = [groups[trt] for trt in trts if trt in groups]
    t0 = time.time()
    curves = calc_hazard_curves(sel_groups, sitecol, imtls, gsim_by_trt, truncation_level=99.0)
    poe = list(curves[0][0])
    print(f"[oq] {label}: {time.time()-t0:.1f}s -> poe={['%.4e' % p for p in poe]}")
    return poe_to_rate(poe)


def asperity_curve():
    """Corre el CLI de asperity para Santiago y parsea su tabla de salida."""
    exe_candidates = [
        REPO / "target" / "debug" / "asperity",
        REPO / "target" / "release" / "asperity",
    ]
    exe = next((p for p in exe_candidates if p.exists()), None)
    if exe is None:
        print("[asperity] binario no encontrado, compilando (cargo build -p asperity-cli)...")
        subprocess.run(["cargo", "build", "-p", "asperity-cli"], cwd=REPO, check=True)
        exe = exe_candidates[0]

    out = subprocess.run(
        [str(exe), "chile", str(SANTIAGO[0]), str(SANTIAGO[1]), str(SANTIAGO[2])],
        capture_output=True, text=True, check=True,
    ).stdout
    rates = []
    for line in out.splitlines():
        m = re.match(r"\s*([\d.]+)\s+([\d.eE+-]+)\s+([\d.]+|inf)", line)
        if m:
            rates.append(float(m.group(2)))
    if len(rates) != len(LEVELS):
        print(out, file=sys.stderr)
        raise RuntimeError(f"se esperaban {len(LEVELS)} niveles, se parsearon {len(rates)}")
    return rates


def report_table(title, asperity, oq):
    print(f"\n=== {title} ===")
    print(f"{'PGA(g)':>8} {'asperity':>14} {'openquake':>14} {'oq/asperity':>12}")
    for lvl, a, o in zip(LEVELS, asperity, oq):
        ratio = o / a if a > 0 else float("inf")
        print(f"{lvl:>8.2f} {a:>14.4e} {o:>14.4e} {ratio:>12.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-intraslab", action="store_true",
                     help="omite la contribucion intraslab completa (~5 min)")
    args = ap.parse_args()

    from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
    from openquake.hazardlib.gsim.montalva_2017 import MontalvaEtAl2017SInter, MontalvaEtAl2017SSlab

    groups = load_sources()

    oq_crustal = oq_curve(groups, ["Active Shallow Crust"], {"Active Shallow Crust": BooreEtAl2014()}, "crustal (113 fallas)")
    oq_interface = oq_curve(groups, ["Subduction Interface"], {"Subduction Interface": MontalvaEtAl2017SInter()}, "interfase (4 zonas)")
    if args.skip_intraslab:
        oq_intraslab = [0.0] * len(LEVELS)
        print("[oq] intraslab OMITIDO (--skip-intraslab)")
    else:
        oq_intraslab = oq_curve(groups, ["Subduction IntraSlab"], {"Subduction IntraSlab": MontalvaEtAl2017SSlab()}, "intraslab (25284 puntos)")
    oq_total = [c + i + s for c, i, s in zip(oq_crustal, oq_interface, oq_intraslab)]

    asp_total = asperity_curve()

    report_table("TOTAL (crustal + interfase + intraslab)", asp_total, oq_total)

    result = {
        "site": {"lon": SANTIAGO[0], "lat": SANTIAGO[1], "vs30": SANTIAGO[2]},
        "levels_pga_g": LEVELS,
        "asperity_total": asp_total,
        "openquake_crustal": oq_crustal,
        "openquake_interface": oq_interface,
        "openquake_intraslab": oq_intraslab,
        "openquake_total": oq_total,
    }
    out_path = HERE / "openquake_parity_result.json"
    out_path.write_text(json.dumps(result, indent=2))
    print(f"\nresultado guardado en {out_path}")


if __name__ == "__main__":
    main()
