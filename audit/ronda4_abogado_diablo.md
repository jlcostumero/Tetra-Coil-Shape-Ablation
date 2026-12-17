# Ronda 4 — Abogado del Diablo (Contra-Análisis Crítico Final) — TC-2026-02

**Manuscrito:** `publication/paper_tc202602.tex` (7 pp., A4) · **SSOT:** `metrics_macros.tex` + `summary_metrics.json` · **PDF:** `paper_tc202602.pdf`
**Fecha:** 2026-12-16 · **Modo:** solo lectura (no se modificó ningún fichero del paquete salvo este informe).
**Predecesores:** Ronda 1 (`ronda1_revisor_academico.md`, REVISION_MAYOR), Ronda 2 (`ronda2_abogado_diablo.md`, SOBREVIVE con correcciones), Ronda 3 (`ronda3_revisor_academico.md`, REVISION_MAYOR).
**Mandato:** atacar lo que los revisores NO atacaron — claims centrales ante un escéptico hostil, supuestos no fundamentados, comparaciones injustas, robustez estadística del Monte Carlo (N=1000 / submuestreo N=200 del jitter) y reproducibilidad del paquete de release.

---

## Veredicto: SOBREVIVE_CON_CORRECCIONES

La tesis central del paper —*el bobinado circular (V2) gana en atenuación a 5R y en holgura mecánica frente a la pirámide, a igual potencia disipada*— **sobrevive** al escéptico hostil: V2-A 41.79 dB y V2-B 43.44 dB vs V0-A 38.0 dB, con gap 19.14/18.99 mm vs 1.76 mm, y con **menos** cobre (424.8 g vs 537.9 g). Ese núcleo es sólido y está bien soportado por el SSOT.

Pero la revisión introduces **tres errores nuevos** que un revisor hostil tacha con la propia Tabla 1 / el propio JSON, y persisten **huecos de reproducibilidad y metodología** que las rondas 1–3 ya flaggearon y no se cerraron. El paper NO es publicable tal cual: necesita correcciones obligatorias (O-1…O-4) antes de la Puerta Final.

---

## Objeciones numeradas

### O-1 (bloqueante, numérica nueva) — "AH-6 the absolute gradient floor" es FALSO
Línea 176: *"XYZ dominates the absolute cavity field (`\tcXYZBcav`) and **AH-6 the absolute gradient floor**"*. Falso: `grad_pk` XYZ = **4.232** mT·m⁻¹·W⁻¹/² < AH-6 = **5.320**. El gradiente pico más bajo de las siete configuraciones es **XYZ**, no AH-6. Las macros `\tcXYZGrad` y `\tcAHSixGrad` están definidas en `metrics_macros.tex` (ll. 100, 117) pero **no se usan** en el `.tex`: la afirmación es un literal sin respaldo SSOT y además contradictorio con los datos. **Fix:** decir "XYZ the absolute gradient floor (`\tcXYZGrad`)" o eliminar la cláusula; usar las macros.

### O-2 (bloqueante, numérica nueva) — La inversión a 10R está mal fundada: "the parent pyramid recovers" es falso en B10 absoluto
Líneas 123, 193 y 201 afirman que a 10R "the parent pyramid recovers: V0-A `\tcVZeroAAttten` > V2-B `\tcVTwoBAttten` > V2-A `\tcVTwoAAttten`". Tres problemas:
1. **Referencia no comparable.** `att10_own_dB` se normaliza contra la referencia *en-fase propia de cada variante*, y esas referencias difieren (B10_ref implícito: V0-A 25.10 nT, V2-A 16.80 nT, V2-B 8.38 nT). Comparar `att10_own` **entre** variantes no es manzanas con manzanas; el ranking "V0-A > V2-B > V2-A" es un artefacto de referencias distintas.
2. **En B10 absoluto la pirámide NO recupera.** B10: V2-B **0.0129 nT** < V0-A **0.0326 nT** < V2-A **0.0355 nT**. V2-B es la **mejor** a 10R en campo absoluto de fuga. "The parent pyramid recovers" es falso.
3. **La explicación causal es falsa para V2-B.** El texto dice "the pyramid's slower far-field decay ($r^{-\tcVZeroADecay}$) overtakes the solenoid's". Pero `decay_exp`: V0-A 5.57, **V2-B 6.00** (decae MÁS rápido que la pirámide), V2-A 4.82. La causalidad solo vale para V2-A, no para V2-B.
**Fix:** o bien comparar B10 absoluto (donde V2-B gana a 10R), o bien declarar explícitamente que `att10_own` es intra-variante y no comparable entre variantes; corregir/eliminar la cláusula causal del decaimiento.

### O-3 (mayor, metadato nuevo) — Masa de cobre de XYZ mal reportada: 522.9 g vs 346.6 g construidos
`t020_completo.py` (l. 525–526) construye XYZ con `build_xyz_baseline()` **sin argumentos** → 12 espiras, r=60 mm, pitch 2.28 mm, masa real **346.6 g** (verificado ejecutando el builder; coincide con `auditoria_piloto.json` `XYZ_piloto_orig=346.62 g`). Pero el script fija `mass=522.9`, que es el valor de la variante **XYZ_EQM de 18 espiras** de TC-2026-01 (`auditoria_piloto.json` `XYZ_igual_masa_r60=522.92 g`). Los resultados EM (R_AC=258.11 mΩ, Q=60.5, L=24.853 µH, B5=240.6 nT) sí se computan sobre las bobinas de 12 espiras reales (L_uH=24.85 es consistente con 12 vueltas, no con 18), de modo que **la física es correcta pero la metadata de masa es errónea en +176.3 g (+51 %)**. El error propaga a `summary_metrics.json` (`copper_mass_g: 522.9`), a la macro `\tcXYZCu` y a la Tabla 1, y al `resumen_ejecutivo_es.md`. **No** afecta a la conclusión de ablación (masas V0/V1/V2 correctas), pero rompe la columna "Cu (g)" de la baseline y el marco de "recursos iguales". **Fix:** reportar 346.6 g (o reconstruir XYZ con 18 espiras si se quiere igualar masa, pero entonces cambian R_AC/Q/B5 y hay que re-evaluar).

### O-4 (mayor, estadística nueva) — Submuestreo N=200 del barrido de fase NO divulgado
`MC_N_PHASE = 200` (l. 83): el barrido de jitter de fase se evalúa solo sobre los **primeros 200 ensayos** de los 1000 (`if trial < MC_N_PHASE`, l. 417). El paper dice "N=1000 per variant" y presenta el sweep de fase como si tuviera la misma potencia estadística, pero el p95 sobre 200 muestras tiene incertidumbre mucho mayor que sobre 1000 (y no se da IC bootstrap para el jitter, solo para ctrl-I). La pendiente "~2 dB/deg" y el "no crossing" V2-B>V2-A se apoyan en n=200. **Fix:** divulgar `MC_N_PHASE=200` en Methods, o subir el submuestreo a N=1000 y dar IC para el jitter.

### O-5 (menor, diseño MC) — Semilla MC compartida entre variantes (pareado, no independiente)
`run_mc_full(...)` se invoca con `seed=MC_SEED=202602` para **las 7** configuraciones (l. 587), y dentro usa `rng = np.random.default_rng(seed)` reiniciado por variante. Esto makes las perturbaciones (±0.2 mm, ±0.5°, ±2 % I, detuning L/C) **idénticas entre variantes** para el mismo índice de trial. Es bueno para comparación pareada, pero significa que el MC **no** es independiente por variante y que cualquier afirmación de "worst case sobre 1000 trials independientes" es engañosa: es el mismo stream de perturbaciones aplicado a 7 geometrías. No es bug, pero debe declararse. **Fix:** nota en Methods ("same perturbation seed across variants → paired comparison").

### O-6 (menor, tabla) — Gap=0.0 de XYZ/AH-6 es placeholder, no medición
Tabla 1 muestra `Gap = 0.0` para XYZ y AH-6 (`\tcXYZGap`, `\tcAHSixGap` = 0.0), porque `gap=None` → `evaluate_config` recibe 0.0. Pero el MC de esas baselines da `min_gap_mc = -1.88 mm` (solape real, 3000/12000 colisiones). El paper dice "all with zero collisions" refiriéndose solo a las 5 variantes (correcto), pero la columna Gap=0.0 de las baselines es un placeholder silencioso que un revisor lee como "holgura nula medida". **Fix:** poner "—" o n/a para baselines, o reportar el solape real.

### O-7 (mayor, reproducibilidad) — `manifest.json` STALE y lacunario
Verificado SHA-256: **8 de 13** ficheros del manifest NO coinciden (las 4 figuras PNG, `metrics_macros.tex`, `references.bib`, `scripts/t010_bibliografia.py`, `scripts/t020_completo.py`). Además el manifest **no incluye** `paper_tc202602.tex` ni `paper_tc202602.pdf` (los dos entregables principales), y su `git_head_at_generation=87dcfb5` está **un commit por detrás** del HEAD actual `b07de07` (T-030 QA). Ronda 3 O-11 lo flaggeó; sin corregir. **Fix:** regenerar el manifest (incluyendo tex+pdf) y alinear git_head antes de la Puerta Final.

### O-8 (mayor, metodología, arrastre ronda 3 O-6) — Renormalización open-V sin especificar en el texto
El código renormaliza `I_openv *= sqrt(P_TARGET / P_v)` (l. 408), es decir re-ajusta la **corriente** tras resolver a tensión fija. El paper (ll. 103, 116) solo dice "renormalized to the same power" sin decir **cómo**. Ronda 2 §3 y ronda 3 O-6 lo exigieron; sigue sin especificarse. **Fix:** una frase: "the open-voltage current is rescaled so that Σ I²R = P_TARGET after solving Z(ω)I=V".

### O-9 (mayor, bibliografía, arrastre ronda 1 O-8a / ronda 3 O-9) — ~25 entradas con autor = nombre de revista
`references.bib` conserva `{IEEE Transactions on Magnetics authors}`, `{Nanotechnology authors}`, `{WPT 2016 authors}`, `{Joos and Paul}`, `{Li and Zhang …}`, etc. (ll. 293, 301, 309, 317, 325, 333, 341, 349, 360, 368, 376, 384, 392, 400, 408, 416, 446, 474). Contradice "cero citas alucinadas". Sin corregir desde ronda 1. **Fix:** completar autores reales.

### O-10 (mayor, bibliografía, arrastre ronda 1 O-8b/c / ronda 3 O-10) — Dos entradas con año/DOI inconsistentes
`sattel2012mpi_coils`: `@article` vol. 435 pero DOI `10.1007/978-3-642-24133-8_50` es capítulo Springer. `nieves2019homogeneidad`: año 2019 pero DOI `10.1063/1.5079476` es *J. Appl. Phys.* vol. 90 (2001). Sin corregir. **Fix:** corregir tipo/año/DOI.

### O-11 (menor, paquete, arrastre ronda 1 O-9 / ronda 3 O-12) — Faltan metadatos de publicación
`publication/` sin `README.md`, `METHODOLOGY.md`, `CITATION.cff`, `.zenodo.json` ni `LICENSE` (CC-BY-4.0). `build_release.py` los espera en su whitelist pero no existen. Sin corregir desde ronda 1. **Fix:** añadirlos.

### O-12 (menor, SSOT, arrastre ronda 3 O-13) — Macros faltantes y sin usar
`tcVZeroBPhLo`/`tcVZeroBPhHi` no definidas (hueco del generador). Y ~27 macros definidas sin consumir (`*Decay`, `*Focus`, `tcXYZGrad`, `tcAHSixGrad`, `tcXYZ/Mc*`, varios `PhLo/PhHi`). No rompe la compilación pero ensucia el SSOT. **Fix:** generar las dos faltantes y podar/consumir sobrantes.

### O-13 (menor, higiene) — Literal "$\sim$40 dB" del estudio padre ×2
Líneas 68 y 78 repiten "$\sim$40\,dB at $5R$" como claim de TC-2026-01. No es métrica de este fork (es cita del padre), pero es un literal sin macro que ronda 3 O-1 contó. Aceptable como referencia al padre, aunque conviene citarlo con su valor exacto o macro. **Fix:** opcional.

### O-14 (menor, tipografía, arrastre ronda 3 O-14) — 4 avisos de float
El log muestra 4 × "`h' float specifier changed to `ht`". Cosmético. **Fix:** `[ht]`/`[!ht]`.

---

## Claims centrales bajo escrutinio hostil (lo que sobrevive y lo que no)

| Claim | ¿Sobrevive? | Evidencia |
|---|---|---|
| "Circular winding beats pyramid for attenuation & clearance at 5R" | **SÍ** | V2-A 41.79 / V2-B 43.44 vs V0-A 38.0 dB; gap 19.14/18.99 vs 1.76 mm; menos cobre (424.8 < 537.9 g). |
| "Pitch is the dominant sensitivity knob for the axial solenoid" | **SÍ (V2-A)** | Barrido monotónico 41.79→21.11 dB; ancla V2-B declarada artefacto de reconstrucción. |
| "Open-V requires active current control" | **SÍ, pero parcialmente tautológico** | La caída (~27.7–29.3 dB) es casi idéntica en las 5 variantes → la domina el detuning ±2 % común, no la forma. Ronda 2 §3 ya lo rebajó a "cota de sensibilidad al detuning"; el paper aún lo vende como hallazgo. |
| "The parent pyramid recovers at 10R" | **NO** | B10 absoluto: V2-B 0.0129 < V0-A 0.0326 nT; `att10_own` no es comparable entre variantes; causalidad del decaimiento falsa para V2-B (O-2). |
| "AH-6 the absolute gradient floor" | **NO** | XYZ 4.232 < AH-6 5.320 (O-1). |
| "V2 uses less copper" | **SÍ** | 424.8 vs 537.9 g correctos (masas de ablación veritas). |

---

## Supuestos no fundamentados / comparaciones injustas detectados

- **Potencia igualada ≠ masa igualada.** Se iguala P=0.6697 W pero el cobre varía 420–538 g. El argumento "less copper" es cierto, pero la comparación no está matcheada en masa; un hostil pedirá una corrida a masa igual (o declarar que la ablación es a igual potencia, no igual material).
- **±2 % L/C detuning** es supuesto de modelo, no caracterización medida (ahora ya en Honest limits vi, bien), pero de él cuelga todo el "collapse" open-V.
- **Renormalización open-V** sin especificar en texto (O-8).
- **`att10_own` cross-variante** usado como si fuera comparable (O-2).
- **XYZ baseline** con masa mal reportada (O-3) y gap placeholder (O-6): la baseline no está descrita con el mismo rigor que las variantes.

---

## Robustez estadística del Monte Carlo

- **N=1000, seed 202602, ±0.2 mm / ±0.5° / ±2 % I:** adecuado para p95 de ctrl-I (IC bootstrap dado, ±~0.2 dB). Sobrevive.
- **Submuestreo jitter N=200:** NO divulgado; p95 sobre 200 es ruidoso y sin IC (O-4).
- **Semilla compartida entre variantes:** comparación pareada, no independiente; debe declararse (O-5).
- **Colisiones:** 0/1000 en las 5 variantes (correcto); XYZ/AH-6 con solape real (-1.88 mm) pero excluidas del claim "zero collisions" (aceptable, ver O-6).
- **MC vs determinista en V2:** `ctrlI_B5_med` V2-A 1.146 vs nominal 1.002; ya disclosed en Honest limits vii (bien).

---

## Reproducibilidad y paquete de release

- **Fugas de rutas locales:** Ninguna. `grep` de las rutas locales del disco de trabajo, del home de usuario y de la ruta Windows del repo en `scripts/`, `salidas/`, `kb/`, `config/`, `tests/`, `audit/`, `publication/*.tex` → **0 hits**. Bien.
- **EXIF en PNG:** Las 4 figuras solo llevan chunks `IHDR/pHYs/IDAT/IEND` (+`Software/dpi`); sin `eXIf/tEXt`. Bien.
- **Secretos:** `find *.secret/*.key/*.pem` → 0. `build_release.py` escanea PAT/PEM/AIRR/rutas y la etiqueta especulativa. Bien.
- **PDF:** metadatos limpios (autor ORCID, sin Creator con ruta, 7 pp., sin JavaScript). Bien.
- **Manifest:** STALE 8/13 + sin tex/pdf + git_head detrás (O-7). Mal.
- **Metadatos de publicación:** faltan CITATION.cff/LICENSE/.zenodo.json/README (O-11). Mal.

---

## Resumen de severidades

| Severidad | Nº | Objeciones |
|---|---|---|
| Bloqueante | 2 | O-1, O-2 |
| Mayor | 5 | O-3, O-4, O-7, O-8, O-9, O-10 *(6)* |
| Menor | 6 | O-5, O-6, O-11, O-12, O-13, O-14 |

**Total: 14 objeciones.** Veredicto **SOBREVIVE_CON_CORRECCIONES**: el núcleo de la ablación (V2 gana a 5R en atenuación+holgura con menos cobre) resiste; pero O-1 y O-2 (errores numéricos nuevos introducidos en la revisión) son bloqueantes, y O-3/O-4/O-7…O-10 deben cerrarse antes de la Puerta Final. O-5/O-6/O-11…O-14 son higiene.

---

## Comprobaciones realizadas (evidencia)

1. **Macros ↔ JSON:** 109 macros `\tc*` definidas; las nominales coinciden con `summary_metrics.json`. Nuevas macros (`tcMcNTrials=1000`, `tcHedgeVTwoDelta=1.65`, `tcHedgeVZeroDelta=2.22`, `tcHedgeVTwoCavRatio=0.469`, `tcHedgeVZeroCavRatio=0.245`, `tcOpenVDropLo/Hi=27.72/29.32`, `tcJitterSlopeLo/Hi=1.98/2.12`, `tcVZeroAAttten=57.73`, `tcVTwoBAttten=56.25`, `tcVTwoAAttten=53.5`, `tcTargetPower=0.6697…`) verificadas contra JSON. Correctas.
2. **XYZ masa:** `build_xyz_baseline()` ejecutado → 12 espiras, L=13.64 m, masa=346.6 g; script reporta 522.9 (valor 18-espiras). Confirmado O-3.
3. **Gradientes:** XYZ 4.232 < AH-6 5.320 < V0-A 5.454 < V0-B 6.624 < V1-A 7.338 < V2-B 11.575 < V2-A 15.816. Confirmado O-1.
4. **B10 absoluto:** V2-B 0.0129 < V0-A 0.0326 < V2-A 0.0355 nT; B10_ref implícito 8.38/25.10/16.80 nT. Confirmado O-2.
5. **Decay:** V0-A 5.57, V2-B 6.00, V2-A 4.82, V1-A 4.93, V0-B 5.58. Confirmada causalidad falsa para V2-B (O-2).
6. **MC:** `MC_N=1000`, `MC_N_PHASE=200`, `MC_SEED=202602` compartido; colisiones 0/1000 (5 variantes), XYZ/AH-6 -1.88 mm. Confirmado O-4/O-5/O-6.
7. **Manifest:** 8/13 SHA-256 mismatch; sin tex/pdf; git_head 87dcfb5 vs HEAD b07de07. Confirmado O-7.
8. **Higiene release:** 0 rutas locales, 0 secretos, PNG sin EXIF, PDF limpio. Confirmado.
9. **Rondas 1–3 arrastradas sin corregir:** O-8 (renorm), O-9/O-10 (bib), O-11 (metadatos), O-12 (macros), O-14 (floats).