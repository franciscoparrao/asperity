#!/usr/bin/env python3
"""Regenera `validation/data/ssm_chile.xml` desde el modelo GEM SARA completo.

`ssm_chile.xml` es el subconjunto REAL (no inventado) de fuentes sísmicas que
`asperity_core::chile` usa: exactamente las 113 fallas corticales, 4 zonas de
interfase y ~25 284 `pointSource` intraslab que caen dentro de Chile — filtrado
del modelo completo de Sudamérica, sin modificar ningún parámetro.

Fuente primaria (CC BY-SA 4.0, GEM Foundation): proyecto SARA v1.0 (050516).
  - `ssm.xml` (523 MB): https://cloud.openquake.org/s/7wLCfkreGG3pCXT
  - Reporte técnico: https://hazard.openquake.org/gem/pdf/sam-report.pdf

Uso (requiere el `ssm.xml` completo ya descargado y descomprimido junto a este
script, o pasar su ruta):
    python3 filter_ssm_chile.py [ruta/a/ssm.xml]

Nota de formato: el `ssm.xml` original declara `xmlns=".../nrml/0.5"` con las
fuentes puestas directamente bajo `<sourceModel>` (sin `<sourceGroup>`) — un
NRML 0.5 "impuro" que `openquake.hazardlib.nrml.to_python` rechaza (pide
envolver en `sourceGroup`, o declarar 0.4). Como la estructura real ya es la de
0.4 (fuentes planas), este script reescribe el namespace a 0.4 en vez de
agregar el envoltorio — más simple y no cambia ni un dato.
"""
import sys
import xml.etree.ElementTree as ET

NS5 = "{http://openquake.org/xmlns/nrml/0.5}"
GNS = "{http://www.opengis.net/gml}"

# Los 4 segmentos reales del contacto interplaca chileno en el modelo SARA
# ("Interface Segment 1-4": Sur/Valdivia-Maule, Centro, Norte, Extremo Norte).
INTERFACE_IDS = {"i03", "i04", "i05", "i06"}

# Mismas 4 bandas de latitud que los segmentos de interfase (ver
# asperity-core/src/chile.rs) para agrupar la sismicidad intraslab agregada.
CHILE_INTRASLAB_BANDS = [(-45.42, -33.30), (-33.30, -27.00), (-27.00, -21.05), (-21.05, -17.50)]


def in_chile_intraslab(lon, lat):
    if not (-76.0 <= lon <= -66.0):
        return False
    return any(lo <= lat <= hi for lo, hi in CHILE_INTRASLAB_BANDS)


def main(ssm_path):
    ET.register_namespace("", "http://openquake.org/xmlns/nrml/0.5")
    ET.register_namespace("gml", "http://www.opengis.net/gml")

    out_elems = []
    n_crustal = n_interface = n_intraslab = 0
    context = ET.iterparse(ssm_path, events=("end",))
    for _event, elem in context:
        tag = elem.tag
        if tag == f"{NS5}simpleFaultSource":
            if elem.get("id", "").startswith("CL-"):
                out_elems.append(elem)
                n_crustal += 1
            else:
                elem.clear()
        elif tag == f"{NS5}complexFaultSource":
            if elem.get("id") in INTERFACE_IDS:
                out_elems.append(elem)
                n_interface += 1
            else:
                elem.clear()
        elif tag == f"{NS5}pointSource":
            if elem.get("tectonicRegion") == "Subduction IntraSlab":
                pos = elem.find(f"{NS5}pointGeometry/{GNS}Point/{GNS}pos")
                lon, lat = map(float, pos.text.split())
                if in_chile_intraslab(lon, lat):
                    out_elems.append(elem)
                    n_intraslab += 1
                else:
                    elem.clear()
            else:
                elem.clear()

    print(f"crustal={n_crustal} interface={n_interface} intraslab={n_intraslab} "
          f"total={len(out_elems)}")
    assert n_crustal == 113, f"esperaba 113 fallas corticales, encontre {n_crustal}"
    assert n_interface == 4, f"esperaba 4 zonas de interfase, encontre {n_interface}"

    root = ET.Element(f"{NS5}nrml")
    sm = ET.SubElement(
        root, f"{NS5}sourceModel",
        {"name": "Chile subset (asperity validation) - GEM SARA v1.0"},
    )
    for e in out_elems:
        sm.append(e)

    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    out_path = "../data/ssm_chile.xml"
    tree.write(out_path, encoding="utf-8", xml_declaration=True)

    # Reescribe el namespace 0.5 -> 0.4 (ver docstring: misma estructura,
    # hazardlib.nrml exige la declaracion que corresponde a esa estructura).
    with open(out_path, encoding="utf-8") as f:
        content = f.read()
    content = content.replace(
        "http://openquake.org/xmlns/nrml/0.5",
        "http://openquake.org/xmlns/nrml/0.4",
    )
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(content)
    print(f"escrito {out_path}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "ssm.xml")
