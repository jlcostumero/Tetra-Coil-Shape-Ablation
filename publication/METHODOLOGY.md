# Metodología — TC-2026-02 (Coil Shape Ablation)

## Motor electromagnético

- Campo: integral de segmento Biot–Savart analítica (`magpylib`), validada contra el
  límite de hilo infinito.
- Inductancia e inductancia mutua: suma de Neumann subdividida ($n_{\text{sub}}=6$
  propia, $4$ mutua) \cite{chan2000neumann,rosa1908mutual}.
- $R_{\text{AC}}$: calculado directamente por `simulacion/em_core.py::r_ac()` — la
  resistencia DC $R_{\text{DC}}=\rho\,\ell/(\pi r_w^2)$ se evalúa sobre la longitud 3D
  exacta de la polilínea (`Coil.length`) y se multiplica por la suma del factor de piel
  de Bessel exacto y el factor de proximidad de Ferreira (intra e inter-bobina)
  \cite{ferreira1989eddy_chapter,ferreira1993conductive_losses}.
- Sistema RLC acoplado en frecuencia: $\mathbf{Z}(\omega)\mathbf{I}=\mathbf{V}$ con
  `scipy.linalg`.

## Igualación de potencia

Todas las variantes se normalizan a la misma potencia disipada
$P=\tcTargetPower$ W (objetivo TC-2026-01) mediante
$I_{\text{rms}} = I_{\text{unit}}\sqrt{P/P_{\text{unit}}}$.

## Excitación y Monte Carlo

- **Control de corriente:** $I^2R$ forzado igual entre variantes.
- **Tensión abierta:** tensión fija, corriente libre bajo desintonía L/C $\pm2\%$
  por canal \emph{y} una perturbación de amplitud de tensión $\pm2\%$ por canal,
  renormalizada a $P$ reescalando las corrientes por canal
  ($\sum_k |I_k|^2 R_k = P$).
- **Jitter de fase:** barrido $0.1$–$5{\deg}$ sobre una submuestra de
  $\tcMcNPhase$ ensayos, con fasor complejo exacto
  $|\vec{B}|=\sqrt{|\vec{B}_{\text{re}}|^2+|\vec{B}_{\text{im}}|^2}$.
- **Semilla compartida** entre variantes → comparación *pareada* (mismo stream de
  perturbaciones aplicado a cada geometría), no independiente por variante.
- Peor caso = percentil 5 de la atenuación a $5R$ (equivalente al percentil 95 de
  $B_{5R}$, que es campo de fuga).

## Métricas

- $\text{att}_{5R}=20\log_{10}(B_{5R}^{\text{AH6}}/B_{5R})$ (dB vs anti-Helmholtz).
- $B_{\text{cav}}$: media de $|\vec{B}|$ sobre rejilla de radio $<35$ mm con
  holgura $\ge3$ mm, normalizada por $\sqrt{P}$.
- Gradiente pico $|\nabla B|$ auditado en $d_{\min}=3,5,10$ mm.
- Barrido de paso $2.15$–$3.50$ mm para V2-A/V2-B.

## SSOT

`summary_metrics.json` → `metrics_macros.tex` → manuscrito. Cero números a mano en
el `.tex`. Manifiesto SHA-256 en `manifest.json` (15 archivos).
