#!/usr/bin/env python3
"""Catálogo instrumental multi-década del norte de Chile (USGS ComCat) para
reestimar la recurrencia G-R de la interfase de subducción vía la cadena
omori → asperity (`GutenbergRichter::from_catalog`).

Región: interfase Segmento 4 "Extremo Norte" (Arica/Iquique) del modelo SARA
—lat [-24, -18], lon [-72, -68]— la misma zona donde omori ya tiene su
catálogo de prueba (Iquique 2014). Ventana 1990-2025 (buena completitud
instrumental). Profundidad ≤ 55 km para aislar la INTERFASE + corteza somera
del intraslab profundo (>60 km) — aproximación de clasificación por
profundidad, documentada (sin mecanismo focal no hay separación perfecta).

Salida: `data/nchile_interface.csv`, columnas time,lon,lat,depth,mag con el
tiempo en días decimales desde 1990-01-01 (formato que consume omori).

NO congelar sin re-correr la validación — como el resto de los datos de la
familia.
"""
import csv
import io
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

LAT = (-24.0, -18.0)
LON = (-72.0, -68.0)
START, END = "1990-01-01", "2025-01-01"
MINMAG = 4.0
MAXDEPTH_KM = 55.0

URL = (
    "https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv"
    f"&starttime={START}&endtime={END}"
    f"&minlatitude={LAT[0]}&maxlatitude={LAT[1]}"
    f"&minlongitude={LON[0]}&maxlongitude={LON[1]}"
    f"&minmagnitude={MINMAG}&orderby=time-asc"
)
T0 = datetime(1990, 1, 1, tzinfo=timezone.utc)
OUT = Path(__file__).resolve().parent / "data" / "nchile_interface.csv"


def main() -> None:
    raw = urllib.request.urlopen(URL, timeout=180).read().decode()
    rows = list(csv.DictReader(io.StringIO(raw)))
    kept = 0
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w") as f:
        f.write("# Catalogo N Chile (USGS ComCat) para recurrencia interfase Segmento 4\n")
        f.write(f"# lat {LAT}, lon {LON}, {START}..{END}, M>={MINMAG}, depth<={MAXDEPTH_KM}km\n")
        f.write(f"# Congelado {datetime.now(timezone.utc).date()}. time = dias desde 1990-01-01Z\n")
        f.write("time,lon,lat,depth,mag\n")
        for r in rows:
            try:
                depth = float(r["depth"])
                mag = float(r["mag"])
            except (ValueError, KeyError):
                continue
            if depth > MAXDEPTH_KM:
                continue
            t = datetime.fromisoformat(r["time"].replace("Z", "+00:00"))
            days = (t - T0).total_seconds() / 86400.0
            f.write(f"{days:.6f},{r['longitude']},{r['latitude']},{depth},{mag}\n")
            kept += 1
    print(f"{len(rows)} eventos ComCat, {kept} con depth<={MAXDEPTH_KM}km -> {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
