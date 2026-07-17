# Validación de `asperity`

Objetivo declarado en `CLAUDE.md`: *"Paridad contra OpenQuake (curvas de peligro) + test suite PEER PSHA validation."* Dos validaciones, complementarias, viven acá:

1. **Contra OpenQuake** (este documento, secciones de abajo): paridad de curva de peligro completa (crustal + interfase + intraslab) para un sitio real (Santiago), corriendo `openquake.hazardlib` sobre **las mismas fuentes reales** que usa `asperity_core::chile`. Valida el pipeline completo con geometría real, pero depende de un solo software de referencia.
2. **Contra PEER (2010) Report 2010/106** (sección "Validación independiente" al final): un caso con solución analítica EXACTA, publicada por un grupo de trabajo de 10+ códigos PSHA independientes (ninguno OpenQuake) — no depende de ningún software específico. Vive como tests de Rust normales (`crates/asperity-core/tests/peer_2010_106_set1_case1.rs`), no como script Python.

No es una validación de las GMPEs en sí — eso ya está hecho y es exacto: `tremor-core/tests/gmpe_parity.rs` verifica BSSA14/ASK14/Montalva17 contra `openquake.hazardlib` punto a punto, tolerancia 1e-8 en ln(mediana)/φ/τ (ver `validation/reference/gmpe_reference.py` en el repo de `tremor`). Lo que se valida contra OpenQuake acá es el **pipeline completo**: geometría de fuente real → distribución de distancia → integral de Cornell-McGuire → curva de peligro, comparado contra el cálculo nativo de OpenQuake sobre la geometría real sin simplificar.

## Cómo correr esto

```bash
python3 -m venv /ruta/a/venv
source /ruta/a/venv/bin/activate
echo "gdal==$(gdal-config --version)" > constraints.txt   # fijar gdal a la version del sistema
pip install "gdal==$(gdal-config --version)"
pip install openquake.engine fiona -c constraints.txt      # fiona: dependencia no declarada de hazardlib.gsim

cd /ruta/a/asperity
cargo build -p asperity-cli
python3 validation/openquake_parity.py
```

Toma ~4 minutos (la contribución intraslab evalúa 25 284 `pointSource` uno por uno — OpenQuake no los agrega, a diferencia de `asperity`). `--skip-intraslab` corre solo crustal+interfase en ~15 s si solo se quiere iterar rápido.

`validation/data/ssm_chile.xml` (38 MB, ya incluido) es el subconjunto real de Chile filtrado del modelo GEM SARA v1.0 completo (`ssm.xml`, 523 MB, CC BY-SA 4.0) — exactamente las 113 fallas corticales + 4 zonas de interfase + ~25 284 `pointSource` intraslab que `asperity_core::chile` usa, sin modificar ningún parámetro. Se regenera con `reference/filter_ssm_chile.py` si se necesita una copia fresca del modelo GEM.

## Resultado histórico (2026-07-16, antes del escalamiento M→área en `AreaSource`)

Estos números son el punto de partida — se conservan para que quede
trazable cuánto movió cada incremento de v2. El resultado ACTUAL está en la
sección "Actualización (interfase)" más abajo.

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ / asperity |
|---------|-------------------|---------------------|----------------|
| 0.05    | 7.045e-2          | 9.751e-2            | 1.38           |
| 0.10    | 2.556e-2          | 3.936e-2            | 1.54           |
| 0.20    | 7.485e-3          | 1.257e-2            | 1.68           |
| 0.30    | 3.169e-3          | 5.611e-3            | 1.77           |
| 0.50    | 8.621e-4          | 1.702e-3            | 1.97           |
| 0.75    | 2.491e-4          | 5.648e-4            | 2.27           |
| 1.00    | 9.220e-5          | 2.362e-4            | 2.56           |

Período de retorno (interpolación log-log sobre la curva):

| Retorno | asperity PGA | OpenQuake PGA | Δ  |
|---------|--------------|----------------|----|
| 475 años (NCh433-ish) | 0.352 g | 0.456 g | −23% |
| 2475 años (MCE-ish)   | 0.641 g | 0.838 g | −24% |

**No hay paridad exacta, y no se esperaba.** `asperity` subestima el peligro real (calculado con la geometría de ruptura completa de OpenQuake) por un factor que crece de ~1.4x a niveles de PGA bajos/frecuentes a ~2.6x en la cola rara de la curva. La causa está identificada y ya documentada en el código como limitación de v1 (`chile.rs`, `source.rs`): **`asperity` no escala el tamaño de la ruptura con la magnitud.**

## Por qué la brecha, componente por componente

Corrida con `--skip-intraslab` primero para aislar cada pieza (mismo GSIM, misma fuente, solo cambia si la geometría es fija o M-dependiente):

| Componente | asperity (ν/año @0.3g) | OpenQuake (ν/año @0.3g) | ratio |
|---|---|---|---|
| Cortical (113 fallas, BSSA14, rake real, M-scaling v2) | 6.06e-4 | 2.97e-4 | **0.49** (asperity > OQ) |
| Interfase (4 zonas, Montalva17 interfase) | 1.11e-3 | 1.91e-3 | 1.72 (OQ > asperity) |
| Intraslab (4 zonas agregadas, Montalva17 intraslab) | 1.45e-3 | 3.40e-3 | 2.34 (OQ > asperity) |

Tres causas, todas ya nombradas en los docstrings del código como simplificación V1 explícita (no bugs):

1. **Interfase e intraslab — sin escalamiento M→área de ruptura.** `AreaSource` (usada para ambos) reduce toda la fuente a una grilla fija de puntos con distancia hipocentral, la misma para cualquier magnitud (`source.rs`: *"V1: sin distribución en profundidad"* — tampoco hay distribución de tamaño de ruptura). OpenQuake sí: a M9.6 en el segmento Sur, la ruptura (`StrasserInterface` MSR) ocupa buena parte del plano de falla real y se acerca mucho más al sitio que el centroide de una celda de grilla. Los eventos grandes (que dominan la cola alta de la curva) quedan sistemáticamente más lejos en `asperity` que en la realidad — de ahí que el ratio OQ/asperity *crezca* con el nivel de PGA en ambos componentes.

2. **Intraslab — profundidad agregada por zona, no por celda.** `asperity` usa una profundidad hipocentral representativa por zona (128–184 km, ver `chile.rs`); OpenQuake usa la profundidad real de cada uno de los 25 284 puntos. La variabilidad perdida (algunas celdas reales son más someras que el promedio de su zona, y por lo tanto más cercanas en términos de atenuación) empuja en la misma dirección que (1).

3. **Cortical — dirección opuesta, magnitud menor.** Acá `asperity` da MÁS peligro que OpenQuake, no menos. `FaultSource` sí tiene geometría de ruptura fija por falla (no por punto de grilla), así que el efecto (1) es más chico; lo que domina es que OpenQuake escala el área de ruptura hacia ABAJO para las magnitudes bajas-a-medias que dominan la tasa (la G-R decae exponencial, la mayoría de los eventos están cerca de `m_min`=6.05) — una ruptura pequeña flotando a lo largo de la traza no siempre queda debajo del sitio (a diferencia del plano de tamaño fijo de `asperity`, que sí). Se probó también si el mecanismo focal (`FaultMechanism::Unspecified` uniforme vs el `rake` real por falla) explicaba la brecha — **no**: usar el mecanismo real (rumbo/inversa/normal correcto por falla, clasificado desde `rake` con la convención de `boore_2014.py`, ver `crustal_mechanisms()`) cambió el resultado en <3%. Ya quedó incorporado al código igual, porque es lo correcto (los datos reales ya estaban ahí, no hay razón para no usarlos).

## Qué NO es esta brecha

- No es un error de las GMPEs (paridad 1e-8 ya verificada en `tremor`).
- No es un error de la integral de Cornell-McGuire (la suma sobre fuentes/magnitud/distancia es lineal y ya tiene tests de linealidad en `hazard.rs`).
- No es un error en los datos de zonación (la geometría y G-R de `chile.rs` son una transcripción directa y verificada de `ssm.xml`, sección "Discrepancia documentada" en el docstring del módulo aparte).

Es, específicamente, la ausencia de escalamiento magnitud→área de ruptura — que el propio `CLAUDE.md` y los docstrings de `source.rs`/`chile.rs` ya señalaban como **explícitamente fuera de v1** ("escalamiento M→área de ruptura en `FaultSource` (Wells & Coppersmith)... queda para v2"). Esta validación le pone un número: ese diferimiento cuesta hoy un factor ~1.4-2.6x según el nivel, y ~23-24% en el PGA de diseño a 475/2475 años.

## Actualización (2026-07-16, v2 parcial): escalamiento M→área en `FaultSource`

Se implementó `asperity_core::scalerel` (Wells & Coppersmith 1994 por
mecanismo + Strasser et al. 2010 interfase/intraslab, coeficientes
verificados contra `openquake.hazardlib.scalerel.{wc1994,strasser2010}`) y se
aplicó a `FaultSource` (cortical): la ruptura ahora escala su tamaño con M
(recortada al plano real de la falla, misma lógica que
`simple_fault.py::_get_rupture_dimensions`) y flota en `N_FLOAT=7`
posiciones a lo largo del rumbo dentro del largo real — antes usaba el plano
completo fijo para cualquier M. Los números de las secciones anteriores YA
incluyen este cambio (se re-corrió todo después de implementarlo).

**Resultado para Santiago: el efecto fue marginal (<1% en la curva total,
cortical @0.3g pasó de 6.11e-4 a 6.06e-4 — el ratio OQ/asperity sigue en
~0.49).** No es un bug: se diagnosticó puntualmente con `CL-001a` (San
Ramón, la falla cortical mapeada más cercana a Santiago) — el sitio
(-70.65,-33.45) está a ~11 km de la proyección en superficie de esa traza, y
a esa distancia PERPENDICULAR el Rjb apenas cambia entre flotar una ruptura
de 11 km o usar el plano completo de 28 km (flotar a lo largo del rumbo
importa cerca del final de la traza o directamente encima, no a 11 km de
distancia perpendicular — confirmado imprimiendo la distribución de
distancia real por magnitud para esa falla). Sumado a que el componente
cortical nunca fue el driver dominante de la brecha total (interfase e
intraslab, ambos vía `AreaSource`, pesan más), el número final casi no se
movió.

**Conclusión:** la geometría cortical fija no era, para este sitio en
particular, la causa principal de la brecha — el driver real sigue siendo
`AreaSource` (interfase/intraslab), que todavía no escala con M. El código y
los tests quedan igual de correctos (usar la geometría/mecanismo real de
cada falla es lo correcto independientemente del efecto en Santiago — otro
sitio más cerca de una falla cortical específica sí lo notaría), pero el
próximo paso que de verdad mueve la aguja es `AreaSource`.

## Actualización (2026-07-16, v2 continuado): escalamiento M→área en `AreaSource` (interfase)

`AreaSource` ahora soporta escalamiento M→área opcional
(`AreaSource::with_scaling`): a cada magnitud, la distancia horizontal de
cada celda de grilla se reduce por la mitad del ANCHO de la ruptura
(`aspect_ratio=1.0`, real de `ruptAspectRatio` en `ssm.xml`), capado al
**ancho sismogénico real de la zona**. Solo se aplica a `Rjb`/`Rrup`
(distancia a la superficie de ruptura, que sí se acerca al crecer el área) —
`Rhypo` (Montalva intraslab) queda **sin corrección a propósito**: es
distancia al hipocentro, un punto, y agrandar el área de ruptura no acerca
el hipocentro al sitio (confirmado contra `REQUIRES_DISTANCES` de
`AbrahamsonEtAl2015SSlab` en `openquake.hazardlib`, la base de
`Montalva17::intraslab`). Se aplicó a las 4 zonas de interfase; intraslab
queda con la misma limitación que antes (ver "Próximos pasos").

**Primer intento, descartado:** usar un disco de área libre
(`radio=√(área(M)/π)`, sin capar) da M9.6 → área≈460 000 km² → radio≈381 km
— mayor que la zona ENTERA. Con eso, el ratio OQ/asperity para interfase
pasó de subestimar (1.0-1.7x, la brecha original) a SOBREestimar peor en la
dirección contraria (0.35-0.99x) — la curva total llegó a invertirse
(asperity > OpenQuake en los niveles altos). No fue el bounding box lon/lat
de la zona lo que arregló esto tampoco (un segmento largo y curvo como el
contacto interplaca tiene un bounding box dominado por su LARGO a lo largo
del rumbo, no por su ancho real — capar ahí solo bajó el radio de 381 a
~283 km, sin cambiar casi nada el resultado). Lo que sí funcionó: calcular
el **ancho sismogénico real** de cada zona como distancia 3D real entre el
borde superior y el inferior de `ssm.xml` (promediada en varios puntos a lo
largo del rumbo) — 184-200 km para las 4 zonas de Chile, consistente con
anchos reales de zonas de subducción — y usarlo como tope. Este ancho real
ahora vive en `chile.rs` (`InterfaceZoneData::width_km`), no un
estimado geométrico del polígono.

**Resultado para Santiago — interfase sola:**

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ/asperity |
|---|---|---|---|
| 0.05 | 2.777e-2 | 2.842e-2 | 1.02 |
| 0.10 | 1.272e-2 | 1.234e-2 | 0.97 |
| 0.20 | 4.851e-3 | 4.167e-3 | 0.86 |
| 0.30 | 2.498e-3 | 1.911e-3 | 0.77 |
| 0.50 | 9.560e-4 | 5.978e-4 | 0.63 |
| 0.75 | 3.974e-4 | 2.024e-4 | 0.51 |
| 1.00 | 1.984e-4 | 8.530e-5 | 0.43 |

Casi paridad exacta en 0.05-0.10g (antes 1.38-1.54x subestimado). Queda una
sobre-corrección residual en la cola alta (0.43x a 1.0g — asperity ahora da
~2.3x MÁS que OpenQuake ahí, en vez de ~2x menos como antes) — mejor que el
estado pre-v2 en magnitud absoluta del error, pero cambió de signo en el
extremo. Causa probable: el *floating* real de OpenQuake por nodal planes
reparte la probabilidad de posición a lo largo de TODO el rumbo (~650-1380
km), mientras el achique de `asperity` aplica la misma reducción de ancho a
CADA celda de grilla por igual, sin ese reparto — sobre-representa "cerca"
para más celdas de las que debería en los M más grandes. No se afinó más en
este incremento (ver "Próximos pasos").

**Resultado combinado (crustal + interfase + intraslab), Santiago:**

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ/asperity |
|---|---|---|---|
| 0.05 | 7.632e-2 | 9.751e-2 | 1.28 |
| 0.10 | 2.968e-2 | 3.936e-2 | 1.33 |
| 0.20 | 9.744e-3 | 1.257e-2 | 1.29 |
| 0.30 | 4.556e-3 | 5.611e-3 | 1.23 |
| 0.50 | 1.497e-3 | 1.702e-3 | 1.14 |
| 0.75 | 5.440e-4 | 5.648e-4 | 1.04 |
| 1.00 | 2.488e-4 | 2.362e-4 | 0.95 |

Período de retorno:

| Retorno | asperity PGA | OpenQuake PGA | Δ |
|---|---|---|---|
| 475 años | 0.428 g | 0.457 g | −6.3% (antes −23%) |
| 2475 años | 0.837 g | 0.838 g | −0.1% (antes −24%) |

La brecha total pasó de 1.4x-2.6x (creciente con el nivel) a 1.0x-1.3x
(pareja, sin tendencia clara) — y en los dos períodos de retorno de diseño
más usados (475 y 2475 años) la diferencia hoy es del orden del ruido
numérico, no de un sesgo sistemático. Intraslab (el otro componente vía
`AreaSource`) sigue sin escalar con M — la mejora de acá vino solo de
interfase, y el resultado combinado ya la refleja porque intraslab no
cambió. Ver la siguiente sección para el fix de intraslab.

## Actualización (2026-07-16, v2 continuado): profundidad real por banda en intraslab

Confirmado ANTES de tocar código (revisando `abrahamson_2015.py` en
`openquake.hazardlib`: `AbrahamsonEtAl2015SInter.REQUIRES_DISTANCES={'rrup'}`
vs `AbrahamsonEtAl2015SSlab.REQUIRES_DISTANCES={'rhypo'}`) que el
escalamiento M→área que arregló interfase NO tiene justificación física para
intraslab: Rhypo es distancia al hipocentro, un punto — agrandar el área de
ruptura no lo acerca al sitio. El driver real de la brecha intraslab, ya
identificado en la sección "Por qué la brecha" (causa 2), es otro: `asperity`
agregaba los 25 284 `pointSource` reales de cada zona a una sola profundidad
promedio (128-184 km), mientras OpenQuake usa la profundidad real de cada
punto individual.

Verifiqué la correlación profundidad-posición en los datos reales antes de
elegir la técnica: 0.65-0.90 (Pearson, profundidad vs longitud) en las 4
zonas — los eventos más profundos caen sistemáticamente más al
este/interior, siguiendo el buzamiento real de la placa. Promediar a una
sola profundidad por zona no solo perdía la variabilidad, perdía una
correlación real y fuerte con la posición.

**Fix:** cada una de las 4 zonas intraslab se subdivide en 5 bandas de
profundidad real (los 25 284 puntos, ordenados por profundidad hipocentral
real y partidos en 5 grupos de igual conteo por zona — 20 sub-zonas en
total). Por banda: profundidad = media real de esos puntos (no de toda la
zona); polígono = bounding box real de las coordenadas de ESOS puntos (no
el de toda la zona — dado que la correlación con la posición es real, esto
importa: la banda más somera de la zona "sur" queda en lon
[-73.48,-70.47], la más profunda en [-72.40,-67.20], un corrimiento real
hacia el este); G-R (a, b) reajustado por regresión sobre la suma de tasas
de solo esos puntos, misma metodología que antes. `intraslab_zones()` ahora
devuelve 20 `AreaSource` en vez de 4; `chile_hazard_curve` ya iteraba
genéricamente sobre el resultado de esa función, así que no necesitó
cambios — construye una instancia de `Montalva17::intraslab(depth)` por
sub-zona automáticamente.

**Resultado para Santiago — intraslab solo:**

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ/asperity |
|---|---|---|---|
| 0.05 | 5.576e-2 | 6.728e-2 | 1.21 |
| 0.10 | 1.988e-2 | 2.569e-2 | 1.29 |
| 0.20 | 5.572e-3 | 7.775e-3 | 1.40 |
| 0.30 | 2.323e-3 | 3.403e-3 | 1.46 |
| 0.50 | 6.581e-4 | 1.027e-3 | 1.56 |
| 0.75 | 2.096e-4 | 3.443e-4 | 1.64 |
| 1.00 | 8.554e-5 | 1.457e-4 | 1.70 |

De ratio 1.44x-4.06x (creciente fuerte, con una sola profundidad por zona) a
**1.21x-1.70x** (creciente mucho más suave) — confirma que la profundidad
agregada era efectivamente el driver dominante de la brecha intraslab, no
una causa secundaria.

**Resultado combinado (crustal + interfase + intraslab), Santiago — actual:**

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ/asperity |
|---|---|---|---|
| 0.05 | 8.543e-2 | 9.751e-2 | 1.14 |
| 0.10 | 3.429e-2 | 3.936e-2 | 1.15 |
| 0.20 | 1.151e-2 | 1.257e-2 | 1.09 |
| 0.30 | 5.427e-3 | 5.611e-3 | 1.03 |
| 0.50 | 1.799e-3 | 1.702e-3 | 0.95 |
| 0.75 | 6.549e-4 | 5.648e-4 | 0.86 |
| 1.00 | 2.984e-4 | 2.362e-4 | 0.79 |

Período de retorno:

| Retorno | asperity PGA | OpenQuake PGA | Δ |
|---|---|---|---|
| 475 años | 0.465 g | 0.457 g | **+1.9%** (venía de −6.3%, originalmente −23%) |
| 2475 años | 0.895 g | 0.838 g | **+6.8%** (venía de −0.1%, originalmente −24%) |

Prácticamente paridad en los dos retornos de diseño — asperity pasó de
subestimar sistemáticamente a estar dentro de un ±7%, con un leve sesgo
hacia sobreestimar en niveles altos (el residual de interfase documentado
arriba, que quedó sin refinar a propósito, empieza a notarse en la cola).
Considerando que se partió de una subestimación de 23-24% en los retornos de
diseño, este es un resultado sólido para el estado actual de v2.

## Actualización (2026-07-16, v2 refinamiento): la reducción de ancho solo va perpendicular al rumbo

Diagnóstico antes de tocar código: imprimí la distribución de distancias real
de la zona "sur" (403 celdas de grilla) para Santiago a distintas magnitudes.
La celda más cercana ya daba 34-48 km (no había una sobre-concentración
masiva de celdas "cerca"), así que el problema no era cuántas celdas se
acercaban — era CUÁNTO se acercaba cada una, y en qué dirección.

**La causa real:** la grilla de `AreaSource` YA reparte las celdas a lo largo
de TODO el rumbo de la zona (≈650-1380 km) — eso ya cumple, por construcción,
el mismo rol que el *floating* de OpenQuake en la dirección a lo largo del
rumbo (una celda al norte de Santiago y otra al sur ya tienen distancias
distintas, correctamente). El achique que implementé (mitad del ancho de la
ruptura) se restaba de la distancia horizontal TOTAL, sin importar la
dirección — es decir, acercaba por igual a una celda que está lejos a lo
largo del rumbo (donde el ancho de la ruptura NO debería ayudar en nada,
porque el ancho es perpendicular al rumbo por definición) y a una celda que
está cerca en esa misma dirección. Eso duplicaba el efecto del *floating* que
la grilla ya daba gratis, y por eso sobre-corregía más mientras más grande
era el radio de achique (es decir, mientras más alto el nivel de PGA).

**Fix:** calculé el RUMBO real de cada una de las 4 zonas de interfase (igual
método que el ancho: promedio ponderado por longitud de los azimuts de los
segmentos del borde superior real de `ssm.xml` — 11.3°/8.5°/4.8°/324.0° para
sur/centro/norte/extremo norte). `AreaSource::with_scaling` ahora recibe ese
rumbo (agrupado con el resto de los parámetros de escalamiento en un nuevo
struct `AreaScaling`, porque ya eran demasiados argumentos sueltos) y
descompone la distancia horizontal en su componente a lo largo del rumbo y
su componente perpendicular — el achique reduce SOLO la componente
perpendicular, dejando la componente a lo largo del rumbo intacta (ya
cubierta por la grilla).

**Resultado — interfase sola:**

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ/asperity |
|---|---|---|---|
| 0.05 | 2.538e-2 | 2.842e-2 | 1.12 |
| 0.10 | 1.118e-2 | 1.234e-2 | 1.10 |
| 0.20 | 4.011e-3 | 4.167e-3 | 1.04 |
| 0.30 | 1.968e-3 | 1.911e-3 | 0.97 |
| 0.50 | 6.996e-4 | 5.978e-4 | 0.85 |
| 0.75 | 2.720e-4 | 2.024e-4 | 0.74 |
| 1.00 | 1.291e-4 | 8.530e-5 | 0.66 |

De ratio 0.43-1.02 (rango de 0.59, muy sesgado hacia sobreestimar en la cola)
a **0.66-1.12** (rango de 0.46, mucho más parejo en todo el rango) — la cola
alta mejoró de 0.43 a 0.66, acercándose bastante más a 1.0.

**Resultado combinado (crustal + interfase + intraslab), Santiago — actual:**

| PGA (g) | asperity (ν/año) | OpenQuake (ν/año) | OQ/asperity |
|---|---|---|---|
| 0.05 | 8.303e-2 | 9.751e-2 | 1.17 |
| 0.10 | 3.275e-2 | 3.936e-2 | 1.20 |
| 0.20 | 1.067e-2 | 1.257e-2 | 1.18 |
| 0.30 | 4.898e-3 | 5.611e-3 | 1.15 |
| 0.50 | 1.542e-3 | 1.702e-3 | 1.10 |
| 0.75 | 5.295e-4 | 5.648e-4 | 1.07 |
| 1.00 | 2.292e-4 | 2.362e-4 | 1.03 |

Período de retorno:

| Retorno | asperity PGA | OpenQuake PGA | Δ |
|---|---|---|---|
| 475 años | 0.436 g | 0.457 g | **−4.5%** (venía de +1.9%, originalmente −23%) |
| 2475 años | 0.823 g | 0.838 g | **−1.7%** (venía de +6.8%, originalmente −24%) |

La curva combinada ahora es notablemente pareja: 1.03x-1.20x en TODO el
rango de PGA, sin el sesgo creciente hacia sobreestimar en la cola que tenía
la versión isotrópica. En los dos retornos de diseño la diferencia bajó de
+1.9%/+6.8% a −4.5%/−1.7% — mejor en magnitud absoluta y, al volver a ser
negativa (subestimación leve, no sobreestimación), más conservador desde el
punto de vista de diseño sismorresistente.

## Tests de regresión

`chile.rs::tests::openquake_reference_{crustal,interface,intraslab}_only` anclan cada componente contra estos mismos números de referencia — no exigen paridad exacta, pero atrapan una regresión gruesa (una zona que deja de sumar, un factor de escala roto) si algo se rompe en el futuro. Bandas actuales: cortical [0.15,2.5], interfase [0.6,1.2] (actualizada tras la corrección direccional — antes [0.35,1.15]), intraslab [1.0,2.0].

`source.rs::tests::area_source_rrup_scaling_only_shrinks_perpendicular_component` ancla específicamente el comportamiento direccional: con rumbo norte-sur, un sitio muy al norte/sur (a lo largo del rumbo) casi no debe reducir su distancia, mientras uno muy al este/oeste (perpendicular) sí.

## Próximos pasos (validación OpenQuake)

- El residual que queda (±20% según nivel/componente) es razonable para el estado actual de v2 — mayor refinamiento (p. ej. floating explícito con múltiples posiciones a lo largo del rumbo en vez de la aproximación de grilla + achique direccional) queda para si se necesita mayor precisión, no es bloqueante.

## Validación independiente (2026-07-16): PEER (2010) Report 2010/106

Objetivo pendiente del inicio del proyecto: *"test suite PEER PSHA validation"*, explícitamente **sin depender de OpenQuake** (todo lo de arriba sí depende de `openquake.hazardlib` como único árbitro). Esto lo resuelve.

**Fuente:** Thomas, P., Wong, I., & Abrahamson, N. (2010), *"Verification of Probabilistic Seismic Hazard Analysis Computer Programs"*, PEER Report 2010/106, Pacific Earthquake Engineering Research Center — PDF público en <https://peer.berkeley.edu/publications/2010-106>, copia local en `validation/reference/peer_2010_106.pdf`. El reporte documenta un proyecto donde un Working Group de 10 desarrolladores corrió sus propios códigos PSHA (EZ-FRISK, HAZ38, OpenSHA, FRISK88M, XCD52/HAZ50/TREE50, HazFX, ALEAS, EQ-Elements, GP-Haz, NEWHAZ, faultsource-20 — el proyecto es de 2001-2010, **ninguno es OpenQuake**, que ni existía como tal entonces) sobre un set de casos sintéticos ("Test Case Set 1"), hasta llegar a consenso o solución analítica exacta.

**Por qué esto es distinto de la sección de arriba:** no se compara contra la salida de un software específico — se compara contra una solución matemática derivable a mano (Cornell-McGuire con parámetros triviales) y contra medianas de GMPE ya publicadas y verificadas por consenso multi-programa, ninguna de las cuales generó `asperity` ni ningún código que `asperity` use.

**Caso implementado — Set 1, Case 1** (`crates/asperity-core/tests/peer_2010_106_set1_case1.rs`, tests de Rust normales, no scripts Python): evento de magnitud única (M 6.5, "delta function") que rompe el plano COMPLETO de una falla vertical strike-slip real de 25 km (coordenadas reales del reporte, Appendix A: extremo sur 38.00000°/-122.000°, extremo norte 38.22480°/-122.000°). Sin variabilidad en magnitud, distancia NI atenuación (sigma=0): la curva de peligro es, por construcción, una función escalón exacta — `ν` (tasa de actividad de falla, dada explícitamente: 2.853×10⁻³/año) para todo nivel bajo la mediana de PGA del sitio, 0 para todo nivel sobre ella. El reporte publica esa mediana YA CALCULADA (Sadigh et al. 1997, roca) para los 7 sitios reales (Table 3.2, p. 15).

Dos cosas se validan, ninguna de las cuales viene "gratis" ni se fabricó:
1. **Geometría real:** construí la falla desde sus coordenadas reales (no le di la distancia — la calculé yo) y verifiqué que `tremor_core::distance::Rupture::rjb` (vía `FaultSource`) reproduce las distancias publicadas (0, 10, 50 km) en los 7 sitios reales — test `rjb_matches_published_distances`.
2. **Integral de peligro:** verifiqué que `hazard::hazard_curve` reproduce la función escalón analítica exacta en los 18 niveles de PGA que el propio reporte pide (0.001 a 1.0g) × 7 sitios = 126 combinaciones — test `hazard_curve_matches_analytical_step_function`. Este test NO reimplementa Sadigh et al. (1997) (no está en `tremor`, hacerlo solo para este caso sería una desviación de alcance) — usa sus 3 medianas ya publicadas como entrada de una GMPE de tabla con sigma=0.

**Bug real encontrado y corregido en el camino:** `GutenbergRichter::bin_rates` daba `0/0 = NaN` cuando `m_max == m_min` (evento de magnitud única/delta — exactamente lo que este caso necesita). Nadie lo había necesitado antes porque `chile.rs` siempre usa rangos de magnitud reales con `m_max > m_min`. Corregido con un caso especial (`m_max <= m_min` → un solo bin con toda la tasa) + test unitario (`bin_rates_delta_function_when_m_max_equals_m_min`).

**Otro hallazgo:** el área de ruptura M-dependiente que agregué en la sesión anterior (`FaultSource.msr`) no tiene forma de representar "área FIJA conocida de antemano, independiente de M" — necesario porque el área real de este caso (Log(A)=M-4, la propia relación del reporte PEER, DISTINTA de Wells & Coppersmith) satura exactamente al plano completo por diseño, no por una relación empírica genérica. Agregué `MagAreaScaling::Fixed { area_km2 }` — un caso de uso real más allá de este test (cualquier fuente de "evento característico" con área ya conocida, no derivada estadísticamente).

**Resultado:** ambos tests pasan. 41 tests unitarios + 2 de integración, clippy limpio.

**Qué queda pendiente (no implementado en este incremento):** el reporte tiene más casos con solución de referencia (Set 1, Cases 2, 4, 5, 6, 7, 9b — "hand calculated solutions", p. 12) que ejercitarían partes de `asperity` que Case 1 no toca: G-R real con múltiples bins de magnitud (Case 5: exponencial truncada; Case 6: normal truncada; Case 7: característico), `AreaSource` con distribución uniforme de point sources (Case 10, 11). A diferencia de Case 1, esos casos NO están tabulados numéricamente en el cuerpo del reporte — solo graficados (Figures 3.17 en adelante), lo que hace más trabajoso extraer valores de referencia precisos (leer coordenadas de un gráfico es menos confiable que una tabla). Además, reproducir el área de ruptura M-dependiente de esos casos (misma Log(A)=M-4 pero ahora variando con M, no fija) requeriría una variante `MagAreaScaling` log-lineal genérica en vez de (o adicional a) `Fixed`. Quedan como extensión futura si se necesita más cobertura — Case 1 ya valida el núcleo (geometría + integral) de forma rigurosa e independiente.

### Caso implementado — Set 1, Case 5 (2026-07-17): modelo G-R exponencial truncado

Extiende la validación independiente de Case 1 a G-R real (múltiples bins de magnitud, no delta) — `crates/asperity-core/tests/peer_2010_106_set1_case5.rs`. Requirió dos piezas nuevas que Case 1 no necesitaba:

1. **GMPE Sadigh et al. (1997) real** (`tremor-core/src/gmpe/sadigh1997.rs`, nueva) — Case 1 evitaba reimplementarla usando las 3 medianas ya publicadas en Table 3.2 como tabla de lookup; para G-R real hacen falta medianas a magnitudes y distancias arbitrarias (no solo M=6.5/R=0,10,50), así que sí había que implementarla. Coeficientes (Tables 2-3 del paper, solo caso roca) verificados uno por uno contra `openquake.hazardlib.gsim.sadigh_1997.SadighEtAl1997`, incluida la interpolación de sigma en SA(3.0) (sin fila propia en la tabla original). 4 tests de paridad a tolerancia 1e-8 en `tremor-core/tests/gmpe_parity.rs`, más 3 tests unitarios propios. La media reproduce EXACTO los 3 valores de Table 3.2 (0.7717/0.3123/0.0497g), confirmado ad hoc durante el desarrollo.
2. **`MagAreaScaling::LogLinear { a, b }`** (`asperity-core/src/scalerel.rs`) — Case 1 tenía M fija (6.5) y usaba `Fixed { area_km2 }` porque el área de PEER (`Log(A)=M-4`) ya saturaba al plano completo por diseño. Case 5 tiene M variable (5.0–6.5), así que el área SÍ depende de M — se necesitaba la relación log-lineal genérica en vez de un valor fijo.

**Metodología del caso:** el reporte especifica sigma=0 para la atenuación ("Sadigh et al. (1997), rock, sigma = 0", p. 17) — no es una simplificación propia, es literal del caso. Con sigma=0, cada combinación (M,R) colapsa a una función escalón exacta (ya lo maneja `hazard_curve` sin cambios: `z=(ln y − ln mediana)/0` da ±∞, `normal_cdf` colapsa a 0 o 1) — la integral de Cornell-McGuire sigue siendo real, sin aproximar.

**Diferencia clave con Case 1 — no hay tabla:** Case 5 solo tiene curvas "Hand Solution" graficadas (Figuras 3.37–3.39, Sitios 4/5/6, log-lineal sin grilla fina), no una tabla numérica. Un primer intento de comparar contra puntos intermedios leídos a ojo del gráfico (p. ej. "cruce de tasa=0.01/año en ~0.17g") falló por ~80% contra el valor real calculado (~0.32g) — la lectura visual de un gráfico log-lineal sin herramienta de análisis de píxeles no es confiable para el tramo intermedio de la curva, así que se abandonó esa comparación en vez de forzar una tolerancia artificialmente ancha para que "pasara". El test final usa en cambio:
- **Ancla exacta de tasa total** (PGA→0): las 3 curvas "Hand Solution" convergen visualmente a 0.0395/año — el mismo número que el reporte publica explícitamente para el Area 1 source (Case 10/11, mismos Mmin/Mmax/b), probablemente reusado a propósito por los autores. Un intento propio de re-derivar esta tasa desde slip-rate (2 mm/año) vía balance de momento sísmico dio ≈0.051 — ~30% de discrepancia no reconciliada (la fórmula exacta de conservación de momento para G-R truncada que usaron los autores no está documentada con suficiente detalle en el reporte). Se usa 0.0395 como ancla (consistente con las curvas publicadas), dejando la discrepancia anotada, no oculta.
- **Cota EXACTA de cola superior** (sin leer gráfico): ninguna combinación (M,R) de la fuente puede superar la mediana de M=6.5 a la distancia mínima del sitio — ya conocida con precisión de Table 3.2 de Case 1 (0.7717g en Sitios 4/6, 0.3123g en Sitio 5). La tasa de excedencia debe ser exactamente 0 en cualquier nivel igual o mayor — verificado a igualdad exacta de punto flotante.
- **Simetría Sitio 4 ≈ Sitio 6** (extremos norte/sur de la falla, por simetría geométrica) y **Sitio 5 (10 km) ≤ Sitio 4/6 (0 km)** en todo nivel — chequeos estructurales, no leídos de ningún gráfico.
- **Orden de magnitud** (tolerancia ±factor ~2-6, explícita) contra el último punto visible de cada curva, que sí es legible con confianza porque queda pegado a la grilla de 0.0001/año o al corte exacto de arriba.

**Resultado:** 7 tests nuevos, todos pasan. Suite completa del workspace: 41 (unitarios) + 2 (Case 1) + 7 (Case 5) tests de integración, clippy limpio en `--all-targets`.

### Caso implementado — Set 1, Case 7 (2026-07-17): modelo característico Youngs & Coppersmith (1985)

Extiende la validación a Fault 1 con el modelo de recurrencia "característico" (Youngs, R.R. & Coppersmith, K.J. 1985, *"Implications of fault slip rates and earthquake recurrence models to probabilistic seismic hazard estimates"*, BSSA 75(4), 939–964, ecuaciones 16/17 p. 954). Parámetros del caso (Table 3.1, p. 12): Mchar=6.2, Mmax=6.45, Mmin=5.0, mismo b=0.9 y slip rate=2mm/año que Case 1/5, Sadigh et al. (1997) roca, sigma=0.

**Decisión de alcance:** este modelo de recurrencia NO se agregó a `asperity_core::recurrence` como tipo de producción — el único que la sub-familia sísmica usa realmente es G-R simple (`GutenbergRichter`, ver `CLAUDE.md`), y añadir un segundo modelo de recurrencia general solo para validar un caso PEER sería alcance no pedido. En cambio, `crates/asperity-core/tests/peer_2010_106_set1_case7.rs` implementa el modelo Y&C 1985 de forma **autocontenida** (privada al test), transcrito directamente del código fuente de `openquake.hazardlib.mfd.youngs_coppersmith_1985.YoungsCoppersmith1985MFD` (constructor con momento total, `_get_rate`, `_get_min_mag_and_num_bins`, y el ajuste de misfit de `from_total_moment_rate`) — no de memoria — y reusa `FaultSource`, `MagAreaScaling::LogLinear` y `Sadigh1997` ya validados en Case 5 para el resto del cálculo. Como `Source`/`hazard_curve` están acoplados a `GutenbergRichter`, la integral de Cornell-McGuire para este caso se recalculó a mano en el test (mismo cómputo, sumando sobre los bins del MFD característico en vez de `GutenbergRichter::bin_rates`).

**Verificación de la transcripción — a diferencia de Case 5:** en Case 5 tuve que anclar la tasa total a un valor leído del gráfico porque mi propia derivación desde slip-rate (vía balance de momento simple) dio ~30% de diferencia sin reconciliar. Para Case 7, en cambio, corrí la implementación REAL de `YoungsCoppersmith1985MFD.from_total_moment_rate(...)` en el venv local (`oq-venv`, ya usado para la validación OpenQuake de Chile) con los parámetros reales de este caso (mu=3×10¹⁰ Pa, área del plano completo de Fault 1 ≈315.04 km², slip rate=2mm/año — mismo momento sísmico total que Case 1/5) y anclé la transcripción Rust contra 5 números exactos (`a_val`, `char_rate`, tasa total, tasa de la parte G-R, tasa de la parte característica) a tolerancia relativa 1e-6 — mismo rigor que la verificación de coeficientes GMPE, aplicado a una fórmula de recurrencia en vez de una ecuación de atenuación. Esta pieza puntual SÍ depende de `openquake.hazardlib` (a diferencia del resto de la validación PEER) — es equivalente en espíritu a usar su código fuente como referencia de transcripción de una fórmula publicada, igual que ya se hizo con los coeficientes de Sadigh1997 en Case 5.

**Confirmación independiente:** la tasa total resultante (≈0.012458/año) coincide visualmente con el punto inicial (PGA→0) de las Figuras 3.52–3.54 (Sitios 4/5/6, "Hand Solution") — justo por encima de la grilla de 0.01/año, tal como se ve en el gráfico. El resto de la metodología (sigma=0 → función escalón exacta, cota exacta de cola superior por la mediana máxima de Case 1, simetría Sitio4≈Sitio6, Sitio5≤Sitio4/6, orden de magnitud en la cola) es idéntica a Case 5.

**Hallazgo durante el ajuste:** el primer intento de cota de orden de magnitud para Sitio 5 comparó la tasa a 0.25g contra un rango pensado para la "cola ya casi extinta" y falló (calculado 1.7×10⁻³, muy por encima del rango esperado) — la curva de Sitio 5 en la Figura 3.53 todavía está en la parte empinada de la caída a 0.25g (recién cae por debajo de la grilla de 0.0001/año entre 0.25g y ~0.27g); el chequeo se movió a 0.3g, donde el valor calculado (2.04×10⁻⁵) sí es consistente con la curva ya fuera del rango visible del gráfico.

**Resultado:** 7 tests nuevos, todos pasan. Suite completa del workspace: 41 (unitarios) + 2 (Case 1) + 7 (Case 5) + 7 (Case 7) tests de integración, clippy limpio en `--all-targets`.
