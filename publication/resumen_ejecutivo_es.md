# Resumen Ejecutivo — TC-2026-02 (Fork A: Ablación de Forma de Bobina)

**Estudio:** `TC-2026-02_ablacion_forma` — ¿Cuánto de la atenuación y robustez del arreglo Stella Octangula depende de la topología y cuánto de la forma del conductor?
**Paper padre:** TC-2026-01 (arreglo de 8 pirámides tetraédricas, Config. A coaxial vertical), publicado en AIRR.SCIENCE como `ARR-2026-4R82ZJE6HS99GR3K` (v1, 2026-12-16), Concept DOI Zenodo `10.5281/zenodo.25249330`.
**Frecuencia de operación:** 100 kHz. **Potencia disipada igualada:** $P = 0.6697$ W en todas las variantes (control de corriente $I^2R$).

---

## 1. Pregunta y diseño

El paper padre mostró que un arreglo de 8 pirámides tetraédricas sobre un octaedro suprime el campo lejano ~40 dB a $5R$ manteniendo una cavidad de trabajo abierta. Este estudio **aísla la forma del conductor**: reconstruye el mismo arreglo con cinco geometrías — pirámide (V0-A), pirámide con modo hedgehog radial (V0-B), pirámide cónica (V1-A), solenoide circular (V2-A) y solenoide circular con hedgehog radial (V2-B) — más dos líneas base públicas (Helmholtz triaxial XYZ y anti-Helmholtz AH-6), todas a igual potencia disipada.

## 2. Resultados principales

| Configuración | Atenuación a $5R$ (dB) | $B_{\text{cav}}$ (µT·W$^{-1/2}$) | Gradiente pico (mT·m$^{-1}$·W$^{-1/2}$) | Cobre (g) |
|---|---|---|---|---|
| V0-A (pirámide, coaxial) | 38.00 | 72.55 | 5.454 | 537.9 |
| V0-B (pirámide, hedgehog) | 40.22 | — | — | 538.0 |
| V1-A (cónica, coaxial) | — | **87.75** (máx. cavidad) | — | — |
| V2-A (solenoide, coaxial) | **41.79** | 60.33 | 15.816 | 424.8 |
| V2-B (solenoide, hedgehog) | **43.44** | 28.27 | 11.575 | 424.8 |
| XYZ (Helmholtz triaxial) | −5.82 | — | — | 346.6 |
| AH-6 (anti-Helmholtz, referencia) | 0.0 | 96.3 | — | — |

- **El solenoide circular gana** en atenuación (V2-A 41.79 dB, V2-B 43.44 dB) y en holgura de alambre, con **menos cobre** (424.8 g vs 537.9 g de la pirámide).
- **La pirámide cónica (V1-A) maximiza el campo en cavidad** (87.75 µT·W$^{-1/2}$) y minimiza $R_{\text{AC}}$ (64.47 mΩ).
- **La pirámide V0-A mantiene el gradiente pico más bajo** (5.454), por lo que el solenoide paga atenuación con un gradiente local mayor: es un *trade-off* de diseño, no una victoria gratuita.
- **El modo hedgehog radial** añade ~1.65–2.22 dB pero reduce el campo de cavidad a 0.47× (V2) / 0.24× (V0).

## 3. Sensibilidades y robustez (Monte Carlo, $N=1000$ por variante)

- **Barrido de paso (pitch):** el paso es la perilla dominante para el solenoide axial. V2-A cae monótonamente de 41.79 dB (paso 2.15 mm) a 21.11 dB (paso 3.50 mm), con $R_{\text{AC}}$ de 134.01 → 71.88 mΩ. V2-B es mucho más plano (37.88 → 32.96 dB). *Caveat honesto:* el ancla del barrido V2-B (37.88 dB) no reproduce su valor tabulado (43.44 dB) por un artefacto de reconstrucción de la hélice radial con override de paso; la *tendencia* es robusta, el offset absoluto no es físico.
- **Control de corriente:** robusto; peor caso V2-B +39.69 dB (a $5R$, p05).
- **Tensión abierta (open-V):** colapso de la atenuación a 6.64–11.37 dB, una caída de ~27.7–29.3 dB **casi idéntica en las cinco variantes** → el colapso lo domina el mecanismo común de desintonía L/C ±2%, no la forma del conductor. Confirma que la arquitectura **requiere control activo de corriente**.
- **Phase jitter (0.1–5°):** V2-B queda por encima de V2-A en todo el rango (sin cruce); todas las variantes comparten ~2 dB por grado.

## 4. Mapa geometría→rendimiento

- **Atenuación y holgura:** bobinar circular (V2) > pirámide (V0).
- **Campo de cavidad:** cónica (V1-A) > pirámide (V0-A) > solenoide (V2).
- **Gradiente pico:** pirámide (V0-A) el más bajo; solenoide el más alto.
- **Sensibilidad al paso:** solenoide axial la más alta; hedgehog la más plana.
- **Robustez:** control de corriente robusto; tensión abierta colapsa (necesita control activo).

## 5. Límites físicos honestos

Capacitancia parásita a MHz, efecto de proximidad, límites térmicos, y el artefacto de reconstrucción del barrido V2-B. El gradiente es un trade-off, no una mejora libre.

## 6. Estado de publicación

Manuscrito IMRaD en LaTeX compilado con tectonic (0 Overfull, 15/15 citas resueltas, cero números hardcodeados — todo vía `metrics_macros.tex`). Cuatro rondas de revisión adversarial completadas. Paquete de release limpio (0 rutas locales, 0 secretos, 0 EXIF). **Pendiente de Puerta Final humana: sin push a GitHub/Zenodo.**
