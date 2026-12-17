# Ronda 2 — Abogado del Diablo (TC-2026-02)

**Auditado:** `publication/paper_tc202602.tex` + `metrics_macros.tex` + `summary_metrics.json` + PDF.
**Método:** contra-argumento cuantitativo contra los números del propio SSOT (no opinión).

## Veredicto: SOBREVIVE (con correcciones obligatorias)

La tesis central —*el bobinado circular (V2) gana en atenuación a 5R y en clearance a igual potencia*— resiste
el ataque: V2-A 41.79 dB y V2-B 43.44 dB vs V0-A 38.0 dB, con gap 19.14/18.99 mm vs 1.76 mm. Eso es sólido.
Pero el manuscrito arrastra **una afirmación contradicha por sus propios datos**, **una inconsistencia SSOT real**
y varias sobre-afirmaciones que hay que recortar antes de publicar.

## Contra-argumentos numerados

1. **"Lowest peak gradient among the shielded variants" está CONTRADICHO.** El abstract dice que los
   solenoides tienen el gradiente pico más bajo "entre las variantes apantalladas". Falso: V2-A tiene
   `grad_pk = 15.816 mT/m/√W`, el **más alto de las siete configuraciones** (V0-A 5.454, V0-B 6.624,
   V1-A 7.338, XYZ 4.232, AH-6 5.32). El término *"shielded variants"* no se define en ningún sitio.
   O se elimina la frase o se redefine; tal como está, un revisor la tacha con la propia Tabla 1.

2. **Inconsistencia SSOT en el pitch sweep de V2-B.** La barrida `pitch_sweep_V2B` en pitch 2.15 mm da
   `att5_vs_ah6 = 37.88 dB` y `B5 = 1.573 nT`, mientras que la tabla principal V2-B da `43.44 dB` y
   `B5 = 0.829 nT` — **misma variante, mismo pitch, 5.56 dB de diferencia**. V2-A sí es consistente
   (p215 = 41.79 = tabla). El ancla del barrido V2-B no reproduce el resultado principal: o el barrido
   usa otra excitación/modo hedgehog, o hay un bug. La conclusión "hedgehog es menos sensible al pitch"
   se apoya en un punto de partida que no cuadra.

3. **El "open-voltage collapse" es en gran parte un artefacto del modelo, no un hallazgo geométrico.**
   La caída es casi idéntica en las cinco variantes: 28.36 / 29.32 / 27.72 / 28.19 / 28.32 dB
   (ctrlI p05 − openV p05). Una dependencia geométrica real daría dispersión; la uniformidad dice que
   la domina el mecanismo común **±2% detuning L/C + renormalización a P**, no la forma del conductor.
   Además la renormalización no está especificada (¿se renormaliza V o se re-ajusta I?), y ±2% es un
   supuesto, no una medición. La afirmación "la arquitectura requiere control activo de corriente" es
   en parte **tautológica**: si fuerza I²R igual y dejas que V flote bajo detuning, claro que gana
   control de corriente. Hallazgo válido, pero hay que rebajarlo de "descubrimiento" a "cota de
   sensibilidad al detuning".

4. **"~2 dB pero mitad de cavity field" solo es cierto para V2.** Ganancia hedgehog: V0 +2.22 dB,
   V2 **+1.65 dB** (no ~2 en ambos). Reducción de cavity: V2-B/V2-A = 0.47 (≈ mitad, correcto), pero
   **V0-B/V0-A = 0.244 (un cuarto, no la mitad)**. El abstract generaliza "halves the cavity field"
   cuando en la pirámide la caída es 4×. Hay que separar los dos casos.

5. **"Circular wins" es selectivo de métrica.** Gana en att5R y clearance, pero **pierde en cavity field**
   (V2-A 60.33 < V0-A 72.55 < V1-A 87.75; e incluso XYZ 244.09 domina) y **pierde en gradiente** (ver §1).
   Además la ventaja se invierte a 10R: `att10_own` V0-A 57.73 > V2-A 53.5 y V2-B 56.25. El titular
   "circular solenoid wins" solo vale en la métrica 5R; a 10R la pirámide recupera. Declarar el ámbito.

6. **Extrapolación a aplicaciones sobre-afirmada.** La intro invoca MPI, hyperthermia, WPT y sensing, pero
   el paper **nunca mapea métrica→requisito de aplicación** (no hay tabla k/Q/grad→MPI, ni B_cav→
   hyperthermia, ni k_ee→WPT). El "geometry–performance map" de las conclusiones es aspiracional: ninguna
   aplicación se cuantifica. La afirmación de originalidad ("to our knowledge, original") tampoco lleva
   búsqueda sistemática descrita. Rebajar a "mapa geométrico" sin promesa aplicada, o añadir la tabla.

7. **El gradient audit no audita tres clearances distintos.** d_min 3 mm y 5 mm dan gradiente **idéntico**
   (15.816, n_pts 1414) para V2-A; solo 10 mm cambia (14.219). El pico lo fija un conductor a >5 mm, así
   que "tres clearances" son en realidad **dos valores distintos**. Y el audit solo cubre V2-A/V2-B: la
   comparación con la pirámide usa el `grad_pk` escalar de la tabla, no el audit.

8. **MC vs determinista desalineado en V2.** `ctrlI_B5_med` V2-B 0.998 nT vs tabla 0.829; V2-A 1.146 vs
   1.002. El valor determinista es optimista frente al peor caso MC (39.69 dB vs 43.44 dB nominal). No es
   error per se (el MC incluye detuning), pero el paper cita el nominal como si fuera el caso típico.

## Supuestos frágiles detectados

- **±2% L/C detuning** es supuesto de modelo, no caracterización medida; de él cuelga todo el "collapse".
- **Renormalización a P** bajo open-voltage: procedimiento no especificado → ambigüedad en la comparación.
- **"Shielded variants"**: término sin definición que sostiene la afirmación de gradiente más falsa.
- **Ancla del pitch sweep V2-B** (37.88 dB) no reproduce el resultado principal (43.44 dB) → integridad SSOT.
- **att5R como métrica única de "ganar"**: la ranking se invierte a 10R y en cavity/gradiente.
- **Originalidad** declarada sin búsqueda de prior art sistemática en el cuerpo del paper.

**Acciones mínimas antes de Puerta Final:** (a) eliminar/redefinir "lowest peak gradient among shielded
variants"; (b) resolver o acotar la discrepancia V2-B pitch-sweep vs tabla; (c) rebajar "open-voltage
collapse" a sensibilidad al detuning y especificar la renormalización; (d) separar "halves cavity" (V2)
de "quarters cavity" (V0) y el gain +1.65 dB de V2; (e) declarar que "wins" vale en 5R/clearance, no en
10R/cavity/gradiente; (f) añadir tabla métrica→aplicación o rebajar la promesa aplicada.