# Resumen Cuantitativo — Piloto Fail-Fast `TC-2026-02` (Fork A: Ablación de Forma)

- **Validación analítica cerrada (solenoide circular):** `Bz_num = 435.057 µT` vs. `Bz_exact = 434.917 µT` (error **`0.0321%`**).
- **Condiciones comunes:** `f0 = 100 kHz`, `P = 0.6697 W` (igual $I^2 R_{\text{AC}}$), `N = 18`, `r_w = 0.95 mm` (1 capa), retorno coaxial central, cavidad libre `r < 35 mm` (`d_min >= 3 mm`).

## Comparativa Principal (`V0-A` vs. `V1-A` vs. `V2-A` vs. `V2-B` Radial)

| Configuración | Cu [g] | Holgura [mm] | `R_AC` [mΩ] | `Q` | `k_ee` | `B_5R` [nT] | `Att_5R` vs AH-6 | Pendiente | `|∇B|/√P` | `B_cav/√P` [µT/√W] | Foco/Fondo | MC `p05` vs AH-6 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `V0-A_Piramide_Coax` | 537.9 | 1.76 | 83.72 | 41.24 | 0.0098 | 1.551 | **+38.00 dB** | `r^-5.57` | 5.454 | **72.55** | 160.4× | +34.24 dB |
| `V1-A_Cono_Circ_Coax` | 420.3 | 5.39 | 64.47 | 51.27 | 0.0106 | 1.971 | **+35.92 dB** | `r^-4.93` | 7.338 | **87.75** | 170.4× | +32.89 dB |
| `V2-A_Cilindro_Coax` | 424.8 | 19.14 | 134.01 | 35.91 | 0.0051 | 1.002 | **+41.79 dB** | `r^-4.82` | 15.816 | **60.33** | 209.2× | +37.79 dB |
| `V2-A_Cilindro_p280` | 424.8 | 19.14 | 93.03 | 43.38 | 0.0114 | 4.922 | **+27.96 dB** | `r^-3.99` | 15.445 | **54.12** | 148.2× | — |
| `V2-B_Cilindro_Radial_Hedgehog` | 424.8 | 18.99 | 134.01 | 35.91 | 0.0178 | 0.829 | **+43.44 dB** | `r^-6.00` | 11.575 | **28.27** | 111.9× | +39.86 dB |
| `V2-B_Cilindro_Radial_Alterno` | 424.8 | 18.99 | 134.01 | 35.91 | 0.0178 | 6.417 | **+25.66 dB** | `r^-5.00` | 14.033 | **57.82** | 75.9× | +25.56 dB |

## Evaluación Puerta Go/No-Go `G-A` (§5 Roadmap)
- Ventaja `V0-A` vs `V1-A`: atenuación `5R` **`+2.08 dB`**, cavidad `B_cav/√P` **`-17.3%`**.
- Ventaja `V0-A` vs `V2-A`: atenuación `5R` **`-3.79 dB`**, cavidad `B_cav/√P` **`+20.3%`**.
- **Veredicto automático `G-A`:** **`PIVOTAR_A_CIRCULARES`**.
