# Protocolo de Prerregistro Metodológico (`T-000`) — `TC-2026-02` (Fork A: Ablación de Forma)

- **Estudio:** `TC-2026-02` — *Coil-Shape Ablation in Self-Shielded Stella Octangula Arrays: Pyramidal vs. Circular/Conical Windings and Go/No-Go Evaluation*
- **Fecha:** 2026-12-16
- **Estado:** `en_revision_humana` (🛑 **Puerta Humana 1** — pendiente aprobación de hipótesis y validación visual 3D en Blender)
- **Estudio padre (solo lectura):** `TC-2026-01` (Zenodo Concept DOI: [`10.5281/zenodo.25249330`](https://doi.org/10.5281/zenodo.25249330), tag Git `v1.0-tc2026-01-published`)

---

## 1. Pregunta Científica Única
En una matriz autoapantallada de 8 bobinas coaxiales (`4 UP +Z [CCW] + 4 DOWN -Z [CW]`) colocadas sobre los 8 ejes de simetría $C_{3v}$ de la *Stella Octangula* a $f_0 = 100\text{ kHz}$ y disipación AC normalizada $P = 0{,}6697\text{ W}$: **¿cuánto del autoapantallamiento hexadecapolar (`+42 dB`) y del rendimiento en cavidad depende de la forma piramidal triangular (`V0`) frente a bobinas circulares cónicas (`V1`) o cilíndricas (`V2`) en exactamente los mismos 8 ejes?**

---

## 2. Variantes SSOT Congeladas (`core/geometry_core.py` + `core/circular_coils.py`)

Todas las variantes comparten los 8 ejes de simetría $C_{3v}$, $N = 18$ vueltas/bobina, hilo de cobre $r_w = 0{,}95\text{ mm}$, rango axial idéntico en $Z$, retorno coaxial central obligatorio ($\nabla\cdot\mathbf{J}=0$) y cavidad central 100% libre ($r < 35\text{ mm}$):

| Variante | Geometría de espira y orientación | Longitud hilo total | Masa Cu | Holgura mín. hilo-hilo | Radio libre cavidad $r_{\min}$ |
| :--- | :--- | ---: | ---: | ---: | ---: |
| **`V0-A` (`TC-2026-01`)** | 8 Pirámides triangulares · Coaxial `±Z` | `20,29 m` | `537,9 g` | `3,52 mm` (`1,76 mm` pared) | `~39,0 mm` |
| **`V0-B` (`TC-2026-01`)** | 8 Pirámides triangulares · Radial al centro | `20,29 m` | `538,0 g` | `10,03 mm` | `~43,8 mm` |
| **`V1-A` *(nueva)*** | 8 Conos circulares ($r_{\text{base}}=32{,}67\text{ mm}$) · Coaxial `±Z` | `16,54 m` (`-18,45%`) | `420,3 g` | **`5,39 mm`** | `39,08 mm` |
| **`V2-A` *(nueva)*** | 8 Solenoides cilíndricos ($r=18{,}50\text{ mm}$) · Coaxial `±Z` | `16,72 m` (`-17,56%`) | `424,9 g` | **`18,89 mm`** | `39,24 mm` |
| **`V2-B` *(nueva, rival SOTA)*** | 8 Solenoides cilíndricos ($r=18{,}50\text{ mm}$) · **Radial al centro** (tipo *OctoMag* aire) | `16,72 m` (`-17,56%`) | `424,9 g` | **`19,30 mm`** | `47,57 mm` |

Baselines congelados heredados (solo lectura de `TC-2026-01`): `XYZ_eq_mass` (3 ch., `522,9 g`) y `AH6_active` (6 ch., `522,2 g`, $m=0$).

---

## 3. Hipótesis Confirmatorias y Criterios de Refutación (Congelados antes de simular)

| ID | Hipótesis | Métrica cuantitativa | Umbral de confirmación | Criterio de refutación |
| :--- | :--- | :--- | :--- | :--- |
| **H1** | **Invarianza del Modo Oscuro por simetría $C_{3v}$:** `V1` y `V2` conservan el decaimiento hexadecapolar ($l=4$) en campo lejano (`5R`, `10R`). | Atenuación ideal a `5R` vs. modo en-fase propio y vs. `AH-6` activo; exponente de decaimiento `5R→10R`. | Atenuación `5R` $\ge +38\text{ dB}$ vs. propio en-fase y $\ge +34\text{ dB}$ vs. `AH-6`, con pendiente $\le r^{-5.0}$. | Si `V1` o `V2` caen por debajo de `+30 dB` o pierden la cancelación $l=1..3$ ($\text{pendiente} > r^{-4.5}$). |
| **H2** | **Ganancia de eficiencia eléctrica en geometría circular:** al eliminar el exceso perimetral triangular (`-18%` de longitud de hilo), `V1` reduce $R_{\text{AC}}$ y mejora la eficiencia de campo en cavidad $B_{\text{cav}}/\sqrt{P}$ a igual $I^2 R_{\text{AC}}$. | $R_{\text{AC}}$ (Bessel + Ferreira) y $B_{\text{cav}}/\sqrt{P}$ ($r < 35\text{ mm}$). | Reducción $R_{\text{AC}} \ge 15\%$ en `V1` respecto a `V0` y mejora $B_{\text{cav}}/\sqrt{P} \ge +10\%$ (o mantenimiento sin pérdida $>5\%$ con `-18%` de cobre). | Si `V1` no reduce $R_{\text{AC}}$ en al menos `10%` o pierde $>15\%$ de $B_{\text{cav}}/\sqrt{P}$ frente a `V0`. |
| **H3** | **Holgura mecánica y robustez Monte Carlo ($N=1000$):** `V1` y `V2` mantienen $\ge 30\text{ dB}$ en $p_{95}$ (`5R` vs. `AH-6`) bajo perturbaciones mecánicas ($\pm 0{,}2\text{ mm}$, $\pm 0{,}5^\circ$) y eléctricas ($\pm 2\%$) con 0 colisiones y holgura superior a `V0`. | `B_{5R,p95}` (dB vs. `AH-6`), colisiones `cKDTree` y holgura mínima. | $p_{05} \ge +30\text{ dB}$ vs. `AH-6` en Ctrl-$I$, `0/1000` colisiones y holgura `V1 > V0` (`5,39` vs. `1,76 mm`). | Si el control de corriente en `V1`/`V2` degrada el $p_{05}$ por debajo de `+20 dB` o aparecen colisiones en MC. |

---

## 4. Puerta Go/No-Go del Programa (`G-A` — §5 del Roadmap)
- **Condición de mantenimiento de pirámides:** `V0` (pirámides) mantiene **$\ge 3\text{ dB}$ de ventaja** en atenuación exterior (`5R` absoluto `nT`) **o** **$\ge +15\%$ de ventaja** en campo útil en cavidad ($B_{\text{cav}}/\sqrt{P}$) frente a `V1`/`V2`.
- **Si NO se cumple:** el programa reorienta los siguientes estudios (`TC-2026-03` Control de Fases/FFP, `TC-2026-05` Escalado 64 bobinas y eventual prototipo) hacia **bobinas circulares (`V1` o `V2`)**, publicando el resultado de ablación de forma transparente.

---

## 5. Estrategia de Validación Sustituta sin Hardware (§3c del Roadmap)
1. **Validación analítica cerrada:** comprobación de $B_z(0)$ de cada solenoide circular (`V2`) contra la fórmula cerrada exacta de Biot-Savart para espira/solenoide circular y de $L$ contra la fórmula de Nagaoka/Rosa (error $< 0{,}5\%$).
2. **Recálculo independiente sin código compartido (Gate `T-030`):** verificación independiente en NumPy puro de `Att_5R` y $B_{\text{cav}}/\sqrt{P}$ para `V1` y `V2`.
3. **Regresión contra `TC-2026-01`:** `V0` debe reproducir exactamente los valores congelados en `publication/summary_metrics.json`.
4. **Declaración obligatoria en el manuscrito:** estudio computacional (TRL 2–3) sin validación experimental en banco, acompañado de protocolo experimental reproducible.
