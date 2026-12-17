# Ronda 3 — Revisor Académico por Pares (TC-2026-02, Fork A: Coil Shape Ablation)

**Manuscrito:** `publication/paper_tc202602.tex` (7 pp., A4) · **SSOT:** `metrics_macros.tex` + `summary_metrics.json` · **Bib:** `references.bib` (56 entradas, 15 citadas) · **PDF:** `paper_tc202602.pdf`
**Fecha:** 2026-12-16 · **Modo:** solo lectura (no se modificó ningún fichero del paquete salvo este informe).
**Predecesores:** Ronda 1 (`ronda1_revisor_academico.md`, REVISION_MAYOR) y Ronda 2 (`ronda2_abogado_diablo.md`, SOBREVIVE con correcciones).

---

## Veredicto: REVISION_MAYOR

El manuscrito ha corregido bien varios puntos de las rondas 1–2 (extremos del barrido de paso, gradiente a 10 mm, "less copper", ancla V2-B declarada como artefacto, "no crossing" del phase jitter, caída open-V ~27.7–29.3 dB). La verificación macro↔JSON da **107/107 macros definidas correctas** y las 15 claves `\cite` existen. Pero persisten **cuatro sobre-afirmaciones bloqueantes** (gradiente/cavity "más baixo/mayor" falsos sobre las siete configs; "roughly halves" solo cierto para V2; inversión a 10R omitida), la promesa "cero números hardcodeados" sigue violada por ~12 derivados, y varias correcciones exigidas en rondas 1–2 (renormalización open-V, bibliografía con autores-revista, metadatos del paquete, manifest) **no se aplicaron**.

---

## Objeciones numeradas

### O-1 (bloqueante, SSOT) — "Cero números hardcodeados" sigue violado (~12 derivados literales)
El encabezado del `.tex` (l. 3–4) proclama que todos los valores provienen de `metrics_macros.tex`, pero la prosa conserva literales derivados del JSON sin macro:
- `\num{0.6697}` ×3 (l. 103, 127, 193) — potencia objetivo (`target_power_w=0.6697278…`).
- `\num{1000}` ×2 (l. 68, 116) — `mc_n_trials`.
- `$\sim$40\,dB` ×2 (l. 68, 78) — claim del estudio padre.
- `$\sim$2\,dB` (l. 68) y `$\sim$1.7--2.2\,dB` ×3 (l. 123, 176, 201) — ganancia hedgehog (real: +1.65 / +2.22).
- `0.47\times` / `0.24\times` ×3 (l. 123, 189, 201) — ratios de cavity (real: 0.469 / 0.245).
- `$+1.65\,\text{dB}$` / `$+2.22\,\text{dB}$` (l. 189) — deltas hedgehog exactos.
- `$\sim$28\,dB` ×2 (l. 166, 191) y `$27.7$--$29.3\,$dB` (l. 166) — caída open-V (real: 27.72–29.32).
- `$\sim$2\,dB per degree` (l. 166) — pendiente jitter (real: 1.98–2.12 dB/deg).
**Fix:** generar macros para potencia, N, deltas/ratios hedgehog, caída open-V y pendiente jitter; sustituir todos los literales. (Frecuencia, potencias de distancia, cotas de pitch/clearance y rangos de jitter/detuning son constantes legítimas y pueden quedar.)

### O-2 (bloqueante, sobre-afirmación) — "V0-A keeps the lowest peak gradient" es falso sobre las siete configs
Ll. 176 y 201 afirman que la pirámide padre conserva el gradiente pico más bajo (`\tcVZeroAGrad=5.454`). Falso: **XYZ 4.232** y **AH-6 5.320** son menores. Solo es cierto restringido a las cinco variantes de ablación. **Fix:** añadir "among the five ablation variants" o comparar solo contra V0-B/V1-A/V2.

### O-3 (bloqueante, sobre-afirmación) — "V1-A maximizes the cavity field" es falso sobre las siete configs
Ll. 176 y 201: "the conical pyramid (V1-A) offers/maximizes the highest cavity field (`\tcVOneABcav=87.75`)". Falso: **XYZ 244.09** domina. (El "lowest $R_{\text{AC}}$" de V1-A, 64.47 mΩ, sí es el mínimo de las siete.) **Fix:** mismo qualifier "among the ablation variants".

### O-4 (bloqueante, sobre-afirmación) — Abstract: "roughly halves the cavity field" solo vale para V2
L. 68: "the radial hedgehog mode adds ~2 dB but roughly halves the cavity field". Cierto para V2 (×0.47) pero **V0 cae a ×0.24 (un cuarto, no la mitad)**. Ronda 2 §4 exigió separar los dos casos; no se corrigió. **Fix:** "halves the cavity field for V2 (×0.47) and quarters it for V0 (×0.24)".

### O-5 (bloqueante, omisión) — La inversión del ranking a 10R no se menciona nunca
`att10_own_dB`: V0-A **57.73** > V2-B 56.25 > V2-A 53.50. El titular "circular solenoid wins" solo es válido a 5R; a 10R la pirámide recupera. Ronda 2 §5 exigió "declarar el ámbito"; el manuscrito no contiene ni una occurrence de "10R"/`att10`. **Fix:** declarar que la victoria de V2 es métrica-5R-specific y añadir la inversión a 10R en Results o Honest limits.

### O-6 (mayor, metodología) — Renormalización open-V sin especificar; ±2% es supuesto, no medición
Ll. 103/116: "renormalized to the same power" sin decir **cómo** (¿se re-ajusta V o se re-fija I?). El ±2% L/C detuning es un supuesto de modelo que sostiene todo el "collapse"; no aparece en `\paragraph{Honest limits.}`. Ronda 2 §3/§63 lo flagged; sin corregir. **Fix:** especificar el procedimiento de renormalización y listar ±2% como limitación de modelo.

### O-7 (mayor, divulgación) — MC vs determinista desalineado en V2 no se disclose
`ctrlI_B5_med`: V2-A 1.146 nT vs nominal 1.002; V2-B 0.998 vs 0.829. El manuscrito cita el nominal como si fuera el caso típico sin revelar el desplazamiento por detuning (Ronda 2 §8). **Fix:** añadir nota en Results/MC o en Honest limits.

### O-8 (menor, numérica) — Rango de collapse open-V mal acotado
Ll. 68/201: "collapse to `\tcVZeroAMcov`--`\tcVTwoBMcov`" = 6.64–11.37 dB. Pero el mínimo real es **V1-A 5.60 dB**. La cota inferior debe ser 5.60, no 6.64. **Fix:** usar min/max reales de las cinco variantes.

### O-9 (mayor, bibliografía) — ~25 entradas con autor = nombre de revista/conferencia
`references.bib` conserva entradas como `{IEEE Transactions on Magnetics authors}`, `{Nanotechnology authors}`, `{WPT 2016 authors}`, `{Joos and Paul}`, `{Li and Zhang …}`, `{IEEE Transactions on Dielectrics and Electrical Insulation authors}`, etc. (ll. 293, 301, 309, 317, 325, 333, 341, 349, 360, 368, 376, 384, 392, 400, 408, 416, 446, 457, 466, 474, 482, 490, 498, 506, 513). Contradice "cero citas alucinadas". Ronda 1 O-8a; sin corregir. **Fix:** completar autores reales.

### O-10 (mayor, bibliografía) — DOS entradas con año/DOI inconsistentes
- `sattel2012mpi_coils`: `@article` vol. 435 pero DOI `10.1007/978-3-642-24133-8_50` es un capítulo Springer (tipo/venue erróneos).
- `nieves2019homogeneidad`: año 2019 pero DOI `10.1063/1.5079476` corresponde a *J. Appl. Phys.* vol. 90 (2001).
Ronda 1 O-8b/c; sin corregir. **Fix:** corregir tipo/año/DOI.

### O-11 (mayor, paquete) — `manifest.json` STALE en 8 de 13 ficheros
Verificado SHA-256: están desactualizados las 4 figuras PNG, `metrics_macros.tex`, `references.bib`, `scripts/t010_bibliografia.py` y `scripts/t020_completo.py` (regenerados tras `generated_at_utc=2026-12-16T18:08:48Z`). **Fix:** regenerar el manifest antes de la Puerta Final.

### O-12 (menor, paquete) — Faltan metadatos de publicación
`publication/` sigue sin `README.md`, `METHODOLOGY.md`, `CITATION.cff` ni `LICENSE` (CC-BY-4.0) que exige la dimensión 5 del protocolo. Ronda 1 O-9; sin corregir.

### O-13 (menor, macros) — Coverage gap y macros sin usar
`tcVZeroBPhLo`/`tcVZeroBPhHi` **no están definidas** (aunque no se usan en el `.tex`, es un hueco de cobertura del generador). Además hay **27 macros definidas pero sin usar** (`*Decay`, `*Focus`, `tcXYZGrad/Mcov/Mcpzero`, varios `PhLo/PhHi`). No es error de compilación, pero ensucia el SSOT. **Fix:** generar las dos faltantes y podar o consumir las sobrantes.

### O-14 (menor, tipografía) — 4 avisos de float
El log muestra 4 × "`h' float specifier changed to `ht`" (ll. 646–663). Cosmético; usar `[ht]` o `[!ht]` en las figuras/tablas.

---

## Comprobaciones realizadas (evidencia)

1. **Macros ↔ JSON:** 109 valores comprobados; **107 macros definidas coinciden exactas** con `summary_metrics.json` (7 configs × 13 métricas + 6 extremos de barrido + 2 gradientes a 10 mm + 8 jitter). Las 2 únicas "mismatches" son macros **ausentes** (`tcVZeroBPhLo/Hi`, ver O-13), no valores erróneos.
2. **Fórmula de atenuación:** `att5_vs_ah6 = 20·log10(ah6_B5/B5)` reproducida para las 7 configs (dif. ≤0.006 dB). Correcta.
3. **Citas:** 15 claves `\cite` → 15/15 existen en `references.bib`. Cero fantasma.
4. **Tipografía/PDF:** 0 `Overfull \hbox`; 7 pp.; página 7 = referencias (8 líneas, aceptable); sin páginas huérfanas.
5. **Higiene de rutas/placeholders:** sin rutas locales del disco de trabajo, sin home de usuario, sin `WP-SERIES-ID`, `0000-0000`, `TODO/FIXME`.
6. **Independencia:** "Jose Luis Costumero Burgos — Independent researcher" + ORCID 0009-0009-6913-6954; sin empresas privadas.
7. **Claims verificados correctos:** "less copper" (424.8 < 537.9) ✓; hedgehog +1.65/+2.22 y cavity ×0.47/×0.24 ✓; open-V caída 27.72–29.32 dB ✓; "V2-B above V2-A, no crossing" en todo el jitter ✓; "~2 dB/deg" ✓; barridos monótonos ✓; ancla V2-B 37.88 vs 43.44 declarada artefacto ✓.
8. **Manifest/git:** `manifest.json` STALE en 8/13 (O-11); HEAD `b07de07` (T-030 QA) con working tree sucio en figures/macros/bib/scripts.
9. **Limitaciones:** `\paragraph{Honest limits.}` presente con 5 ítems, pero le faltan la inversión 10R, el desplazamiento MC-vs-nominal y la ambigüedad de renormalización (O-5/O-6/O-7).

---

## Resumen de severidades

| Severidad | Nº | Objeciones |
|---|---|---|
| Bloqueante | 5 | O-1, O-2, O-3, O-4, O-5 |
| Mayor | 4 | O-6, O-7, O-9, O-10, O-11 *(5)* |
| Menor | 4 | O-8, O-12, O-13, O-14 |

**Total: 14 objeciones.** Veredicto **REVISION_MAYOR**: corregir O-1…O-5 (bloqueantes) y O-6/O-7/O-9/O-10/O-11 (mayores) antes de la Puerta Final; O-8/O-12/O-13/O-14 son higiene.
