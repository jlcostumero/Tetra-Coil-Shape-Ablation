# Ronda 1 — Revisor Académico por Pares (TC-2026-02)

**Manuscrito:** `publication/paper_tc202602.tex` (6 pp., A4) · **SSOT:** `metrics_macros.tex` + `summary_metrics.json` · **Bib:** `references.bib` (56 entradas) · **PDF:** `paper_tc202602.pdf`
**Fecha:** 2026-12-16 · **Modo:** solo lectura (no se modificó ningún fichero del paquete).

## Veredicto: REVISION_MAYOR

El manuscrito supera las comprobaciones tipográficas y de trazabilidad de claves (cero `Overfull \hbox`, `\ref` y `\cite` 100 % resueltas, sin rutas locales ni placeholders, autoría independiente declarada), pero **viola el principio de SSOT absoluto** en al menos seis pasajes: varios números están *hardcodeados* o reutilizan la macro nominal donde el JSON del barrido/auditoría da un valor distinto. Son correcciones aritméticas mecánicas, no de fondo científico.

---

## Objeciones numeradas

### O-1 (numérica, bloqueante) — Barrido de paso: extremos erróneos (línea 156)
La frase dice que la atenuación de V2-A *"falls monotonically from `\tcVTwoAAttfive` dB at 2.15 mm to `\tcVTwoAAttfive` dB at 3.50 mm"* y usa **la misma macro** en ambos extremos. `\tcVTwoAAttfive = 41.79` es el valor **nominal**, no el extremo del barrido. En `summary_metrics.json` (`pitch_sweep_V2A`) la atenuación `att5_vs_ah6_dB` va **41.79 → 21.11**. Igual con V2-B: el texto escribe *"`\tcVTwoBAttfive` to `\tcVTwoBAttfive`"* (43.44→43.44) pero `pitch_sweep_V2B` da **37.88 → 32.96**. La tendencia ("monotonic"/"flatter") es correcta, pero **los dos valores finales son falsos** y la frase se contradice a sí misma ("falls … from X to X").
**Fix:** introducir macros de extremo de barrido (p. ej. `\tcVTwoAAttP215`, `\tcVTwoAAttP350`, `\tcVTwoBAttP215`, `\tcVTwoBAttP350`) generadas desde el JSON y usarlas.

### O-2 (numérica, bloqueante) — Auditoría de gradiente: valor a 10 mm erróneo (línea 146)
*"For V2-A the peak gradient is `\tcVTwoAGrad` at 3 and 5 mm and `\tcVTwoAGrad` at 10 mm (the 10 mm grid drops points, slightly lowering the peak)"*. `\tcVTwoAGrad = 15.816` se repite en los tres casos, pero el JSON (`gradient_audit_dmin.V2-A`) da **15.816 / 15.816 / 14.219**. El propio texto afirma que el pico *baja* a 10 mm y sin embargo inserta el mismo número. (V2-B: 11.575/11.575/11.57 — el 10 mm difiere en el último decimal; aceptable por redondeo, pero conviene macro propia.)
**Fix:** macro `\tcVTwoAGradD10 = 14.219` para el tercer valor.

### O-3 (numérica, bloqueante) — Abstract: "below `\tcVTwoAMcov` for all variants" es falso (línea 68)
`\tcVTwoAMcov = 10.29`. Los `openV_att5_p05_vs_ah6_dB` del JSON son V0-A 6.64, V0-B 6.92, V1-A 5.60, V2-A 10.29, **V2-B 11.37**. V2-B **no** está por debajo de 10.29 (y V2-A es igual, no "below"). La afirmación "colapsa por debajo de 10.29 dB para todas las variantes" es incorrecta.
**Fix:** decir "por debajo de ~11.4 dB" o "a 11.37 dB como máximo (V2-B)".

### O-4 (numérica, bloqueante) — Monte Carlo / phase jitter: valor a 0.1° erróneo y "crossing" falso (línea 166)
*"V2-B is the most robust at small jitter (`\tcVTwoBAttfive` dB at 0.1°)"*: `\tcVTwoBAttfive = 43.44` (nominal), pero `monte_carlo.V2-B.phase_jitter.ph1 = 39.82`. Además *"crossing V2-A toward 5°"* es falso: V2-B (39.82→30.11) permanece **por encima** de V2-A (38.45→28.07) en todo el barrido, sin cruce; y la pendiente no es "~2×" (caídas 9.71 vs 10.38 dB, comparables).
**Fix:** macro de jitter a 0.1° (39.82) y eliminar/corregir la afirmación de cruce y de pendiente 2×.

### O-5 (física, bloqueante) — "packs more copper" contradice el dataset (línea 189)
*"The circular solenoid wins … because the circular cross-section packs **more copper** per unit edge length"*. JSON: `copper_mass_g` V2-A = **424.8 g** vs V0-A = **537.9 g** (y V1-A 420.3 g). La variante circular tiene **menos** cobre, no más. La explicación causal es incorrecta.
**Fix:** reformular (la ganancia viene de la ley de bobinado/sección, no de mayor masa de cobre).

### O-6 (higiene SSOT) — Literales `\num` hardcodeados (líneas 103, 127, 156)
El encabezado del `.tex` proclama *"Cero números hardcodeados"*, pero hay literales: `\num{0.6697}` (×3), `\num{1000}` (×2), `\num{134.01}`, `\num{71.88}`. Los valores son correctos frente al JSON (`target_power_w`, `mc_n_trials`, extremos de `R_AC` del barrido), pero **no provienen de macros** y los dos últimos (134.01/71.88) no existen en `metrics_macros.tex`.
**Fix:** generar macros para potencia objetivo, N de ensayos y extremos de `R_AC` del barrido.

### O-7 (menor) — Rango de masas de cobre invertido (línea 193)
*"the copper masses (`\tcVZeroACu`--`\tcVTwoBCu` g)"* = 537.9--424.8: rango descendente y con extremos que no son min/max reales (420.3--538.0). Usar macros de mínimo/máximo o ordenar ascendente.

### O-8 (menor, bibliografía) — Higiene de `references.bib`
a) Varias entradas tienen **autor = nombre de revista**, no autores reales: `{IEEE Transactions on Magnetics authors}`, `{Nanotechnology authors}`, `{WPT 2016 authors}`, `{Joos and Paul}`, `{Li and Zhang …}`, `{IEEE Transactions on Dielectrics and Electrical Insulation authors}`. Contradice "cero citas alucinadas".
b) `sattel2012mpi_coils` es `@article` con volumen 435/n.º 7 pero su DOI `10.1007/978-3-642-24133-8_50` es de un capítulo Springer (tipo/venue incorrecto).
c) `nieves2019homogeneidad`: año 2019 pero DOI `10.1063/1.5079476` corresponde a *J. Appl. Phys.* vol. 90 (2001) — año/volumen incoherentes.
**Fix:** completar autores reales y corregir tipo/año/DOI de esas tres entradas. (Las **claves** `\cite` sí existen todas: 15/15 resueltas.)

### O-9 (menor, paquete) — Faltan metadatos de publicación
`publication/` no incluye `README.md`, `METHODOLOGY.md`, `CITATION.cff` ni `LICENSE` (CC-BY-4.0) que exige la dimensión 5 del protocolo. `manifest.json`, figuras y `build_release.py` sí están.

### O-10 (herramienta, no bloquea el veredicto) — `audit/audit_consistency.py` no adaptado a este fork
El script determinista emite falsos positivos para TC-2026-02: busca macros `\Metric*` (convención TC-2026-01) y por eso cuenta "0 < 35" cuando el manuscrito usa **69 macros `\tc*`** distintas; exige 25 citas (aquí hay 15) y secciones propias de TC-2026-01 ("retorno coaxial", "Y=0", "H3", "Nivel 2"). Sus checks tipográficos (Overfull, refs, citas, páginas huérfanas) sí pasan. **Recomendación:** parametrizar el script o añadir un validador específico de TC-2026-02; no penalizar el manuscrito por esos ítems ajenos al dominio.

---

## Comprobaciones realizadas

1. **Macros ↔ JSON:** 69 macros `\tc*` usadas, **todas definidas** en `metrics_macros.tex`; verificado valor a valor contra `summary_metrics.json` (7 configs × Cu/Gap/Rac/Q/Kee/B5/att5/Grad/Bcav/Focus/Mcpzero/Mcov + `ah6_B5`). Sin desviaciones en las macros nominales.
2. **Citas:** 15 claves `\cite` → **15/15 existen** en `references.bib` (56 entradas). Cero claves fantasma.
3. **Tipografía/PDF:** `pdftotext` + log → **0 `Overfull \hbox`**, 0 páginas huérfanas, 6 pp. A4, `\ref`/`\cite` resueltas.
4. **Higiene de rutas/placeholders:** sin rutas locales del disco de trabajo, sin `/home/` de usuario, sin `WP-SERIES-ID`, `0000-0000`, `TODO/FIXME/TBD/placeholder`.
5. **Independencia:** autoría "Jose Luis Costumero Burgos — Independent researcher" + ORCID 0009-0009-6913-6954; sin empresas privadas.
6. **Limitaciones:** presentes y honestas como `\paragraph{Honest limits.}` (5 ítems: cuasi-estático 100 kHz, Ferreira aproximado, media de rejilla del cavity, fases independientes, sin modelo térmico). Adecuadas, aunque como párrafo y no sección dedicada.
7. **Coherencia interna abstract↔tabla↔conclusiones:** la tabla 1 y las conclusiones reproducen las macros nominales correctamente; las incoherencias detectadas (O-1…O-5) están en prosa de Results/Discussion/Abstract, no en la tabla.
8. **Paquete:** `manifest.json` (SHA-256, 13 ficheros), 4 figuras PNG, `build_release.py` presentes.
9. **Auditoría determinista:** ejecutado `audit/audit_consistency.py` (ver O-10).
