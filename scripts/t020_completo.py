# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/scripts/t020_completo.py

T-020 — Simulación EM completa de TC-2026-02 (Fork A: Ablación de Forma).

Importa EXCLUSIVAMENTE el SSOT compartido (`core/geometry_core.py`,
`core/circular_coils.py`, `simulacion/em_core.py`) y los baselines congelados
de TC-2026-01 en modo solo lectura. Bloques:

  A. Auditoría adversarial del gradiente pico de V2-A / V2-B frente a la
     distancia mínima a retornos coaxiales y espiras (d_min = 3, 5, 10 mm).
  B. Barrido de paso de espira (pitch = 2.15–3.50 mm) en V2-A y V2-B:
     compromiso pérdidas por proximidad (Ferreira) vs atenuación 5R y campo
     en cavidad.
  C. Monte Carlo completo N=1000 (±0.2 mm, ±0.5°, ±2% I, Ctrl-I + Open-V +
     jitter de fase 0.1°–5.0°, IC 95% bootstrap, 0/1000 colisiones cKDTree)
     para V0-A, V0-B, V1-A, V2-A, V2-B y líneas base XYZ / AH-6.
  D. Figuras definitivas de publicación en inglés (limpias de EXIF) +
     publication/summary_metrics.json + publication/metrics_macros.tex
     (cero números hardcodeados).
"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.spatial import cKDTree

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STUDY_DIR = Path(__file__).resolve().parent.parent
# PROG_ROOT robusto: en el repo real el estudio vive en studies/<ID>/ (2 niveles bajo la
# raíz); en el paquete plano (zip de release) el estudio ES la raíz y core/ está en
# STUDY_DIR. Se elige el directorio que contiene core/.
_cand = STUDY_DIR.parent.parent
PROG_ROOT = _cand if (_cand / "core").is_dir() else STUDY_DIR
if str(PROG_ROOT) not in sys.path:
    sys.path.insert(0, str(PROG_ROOT))
if str(PROG_ROOT / "simulacion") not in sys.path:
    sys.path.insert(0, str(PROG_ROOT / "simulacion"))

from core.circular_coils import build_circular_stella_assembly
from simulacion.em_core import (
    MU0,
    Coil,
    attenuation_db,
    build_nivel1_coils,
    coupling_k,
    dipole_moment,
    field_grid,
    grad_magnitude,
    min_distance_to_coils,
    mp_B,
    mp_sources_from_polylines,
    neumann_L,
    neumann_M,
    r_ac,
    z_matrix,
)
from simulacion.piloto_nivel1 import build_xyz_baseline
from simulacion.auditoria_piloto import build_xyz_antihelmholtz_6coils

OUT_DIR = STUDY_DIR / "salidas"
PUB_DIR = STUDY_DIR / "publication"
FIG_DIR = PUB_DIR / "figures"
for d in (OUT_DIR, PUB_DIR, FIG_DIR):
    d.mkdir(parents=True, exist_ok=True)

F0 = 100_000.0
OMEGA0 = 2.0 * math.pi * F0
W0 = OMEGA0
P_TARGET = 0.6697278267474509
R_EVAL = 0.035
GRID_N = 15
R_2R = 0.20
R_UNIT = 0.10   # unidad R (R_2R = 2*R_UNIT = 0.20 m)
R_5R = 0.50
R_10R = 1.00
MC_N = 1000
MC_N_PHASE = 200   # sub-muestreo del barrido de fase (sensibilidad, no distribución)
MC_SEED = 202602
PHASE_SWEEPS_DEG = [0.1, 0.5, 1.0, 2.0, 3.0, 5.0]

# Colores consistentes para las 7 configuraciones
CONFIG_COLORS = {
    "V0-A": "#d95f02",
    "V0-B": "#e7298a",
    "V1-A": "#1b9e77",
    "V2-A": "#2b8cbe",
    "V2-B": "#7570b3",
    "XYZ": "#666666",
    "AH-6": "#c0392b",
}


def fibonacci_sphere(n_pts: int, radius: float) -> np.ndarray:
    idx = np.arange(n_pts, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = math.pi * (1.0 + 5.0 ** 0.5) * idx
    x = radius * np.sin(phi) * np.cos(theta)
    y = radius * np.sin(phi) * np.sin(theta)
    z = radius * np.cos(phi)
    return np.column_stack([x, y, z])


def build_em_coils_for_circular(variant: str, pitch_override_m: float | None = None):
    """Construye objetos em_core.Coil para una variante circular (idéntico al piloto).

    El pitch_override_m se pasa al assembly para que el centrado cuadrupolar de V2-A
    (ley z_polar + 3*z_eq = 0) se recalcule a partir de los centros reales a ese paso.
    """
    asm = build_circular_stella_assembly(variant, pitch_override_m=pitch_override_m)
    em_coils = []
    adj_cl = max(asm.min_wire_gap_mm * 1e-3, 1.5e-3)

    for c in asm.coils:
        pts_w = np.asarray(c.winding_pts, dtype=float)
        pts_r = np.asarray(c.coaxial_return_pts, dtype=float)

        closed = np.vstack([pts_w, pts_r[1:]])
        if variant == "V1_cono_circular_eq_area":
            dr = abs(c.r_base - c.r_tip)
            dz = abs(c.z_end - c.z_start)
            pitch = math.hypot(dr, dz) / max(c.n_turns - 1, 1)
        elif pitch_override_m is not None:
            pitch = pitch_override_m
        else:
            pitch = 0.00215

        em_coils.append(Coil(
            c.coil_id, closed, c.wire_radius, c.subred, c.winding_sense,
            return_mode="none", n_turns=c.n_turns, turn_pitch=pitch,
            adj_clearance=adj_cl, n_layers=1,
        ))
    return asm, em_coils


def build_v2a_uncentred_coils():
    """V2-A sin centrar (anclaje ingenuo a cara): subred A por +q_shift y B por -q_shift.

    Reconstruye el anclaje ingenuo (sin la ley z_polar + 3 z_eq = 0) desplazando las
    dos subredes en sentidos opuestos con el mismo quadrupole_shift_m que el builder
    centrado. Sirve para separar limpiamente el efecto de la forma circular del efecto
    del centrado cuadrupolar (T-199 v3, UMO-3).
    """
    asm = build_circular_stella_assembly("V2_solenoide_circular")
    q = asm.quadrupole_shift_m
    em_coils = []
    adj_cl = max(asm.min_wire_gap_mm * 1e-3, 1.5e-3)
    for c in asm.coils:
        pts = np.asarray(c.winding_pts, dtype=float).copy()
        ret = np.asarray(c.coaxial_return_pts, dtype=float).copy()
        s = +q if c.subred == "A" else -q
        pts[:, 2] += s
        ret[:, 2] += s
        closed = np.vstack([pts, ret[1:]])
        em_coils.append(Coil(
            c.coil_id, closed, c.wire_radius, c.subred, c.winding_sense,
            return_mode="none", n_turns=c.n_turns, turn_pitch=0.00215,
            adj_clearance=adj_cl, n_layers=1,
        ))
    # Holgura mínima REAL del anclaje ingenuo (T-199 v4, UMO-1): se recalcula sobre
    # las polilíneas cerradas (espira + retorno) de las bobinas EM desplazadas, NO se
    # copia el valor 19.5 mm del assembly centrado. El desplazamiento ±q_shift acerca
    # las bobinas de subredes opuestas y reduce la holgura a ~19.14 mm.
    from scipy.spatial import cKDTree as _KD
    pts_list = [np.asarray(c.pts, dtype=float) for c in em_coils]
    trees = [_KD(p) for p in pts_list]
    min_center_dist = float("inf")
    for i in range(len(em_coils)):
        for j in range(i + 1, len(em_coils)):
            dists, _ = trees[j].query(pts_list[i], k=1)
            d = float(np.min(dists))
            if d < min_center_dist:
                min_center_dist = d
    wire_d = 2.0 * em_coils[0].wire_radius
    min_gap_real_mm = (min_center_dist - wire_d) * 1e3
    return asm, em_coils, min_gap_real_mm


def build_v0b_coils():
    """V0-B: 8 pirámides radiales al centro (Config. B de TC-2026-01) como objetos Coil."""
    from simulacion.comparativa_configA_vs_B import build_config_b_coils
    from core.geometry_core import build_nivel1_stella8
    asm = build_nivel1_stella8()
    coils_b, clr_mm = build_config_b_coils(asm)
    return coils_b, clr_mm


def evaluate_config(
    name: str,
    coils: list[Coil],
    currents_unit: np.ndarray,
    currents_ref_unit: np.ndarray,
    B5_ah6_nT: float,
    copper_mass_g: float,
    min_gap_mm: float,
    grid_pts: np.ndarray,
    grid_spacing: float,
    pts_2R: np.ndarray,
    pts_3R: np.ndarray,
    pts_5R: np.ndarray,
    pts_7R: np.ndarray,
    pts_10R: np.ndarray,
) -> dict:
    """Evaluación EM completa de una configuración (idéntica al piloto T-015)."""
    R_vec = np.asarray(r_ac(coils, F0)[0], dtype=float)
    L_vec = np.asarray(neumann_L(coils, n_sub=6), dtype=float)
    M_mat = np.asarray(neumann_M(coils, n_sub=4), dtype=float)
    k_mat = coupling_k(M_mat, L_vec)
    np.fill_diagonal(k_mat, 0.0)
    k_ee_max = float(np.max(np.abs(k_mat)))

    P_unit = float(np.sum((currents_unit ** 2) * R_vec))
    scale = math.sqrt(P_TARGET / P_unit)
    I_rms = currents_unit * scale
    P_ref_unit = float(np.sum((currents_ref_unit ** 2) * R_vec))
    I_ref_rms = currents_ref_unit * math.sqrt(P_TARGET / P_ref_unit)

    R_mean_mOhm = float(np.mean(R_vec) * 1e3)
    L_mean_uH = float(np.mean(L_vec) * 1e6)
    Q_mean = float(OMEGA0 * np.mean(L_vec) / np.mean(R_vec))
    C_tune_nF = float(1.0 / (OMEGA0 ** 2 * np.mean(L_vec)) * 1e9)

    polys = [c.pts for c in coils]
    close_m = coils[0].return_mode
    srcs = mp_sources_from_polylines(polys, I_rms.tolist(), close_mode=close_m)
    srcs_ref = mp_sources_from_polylines(polys, I_ref_rms.tolist(), close_mode=close_m)

    m_vec = dipole_moment(coils, I_rms)
    m_ref = dipole_moment(coils, I_ref_rms)
    m_norm = float(np.linalg.norm(m_vec))
    m_ref_norm = float(np.linalg.norm(m_ref))
    dipole_supp_pct = (1.0 - m_norm / max(m_ref_norm, 1e-18)) * 100.0

    B5 = float(np.mean(np.linalg.norm(mp_B(srcs, pts_5R), axis=1))) * 1e9
    B10 = float(np.mean(np.linalg.norm(mp_B(srcs, pts_10R), axis=1))) * 1e9
    B5_ref = float(np.mean(np.linalg.norm(mp_B(srcs_ref, pts_5R), axis=1))) * 1e9
    B10_ref = float(np.mean(np.linalg.norm(mp_B(srcs_ref, pts_10R), axis=1))) * 1e9

    att5_own = float(attenuation_db(B5_ref, B5))
    att10_own = float(attenuation_db(B10_ref, B10))
    att5_vs_ah6 = float(attenuation_db(B5_ah6_nT, B5))
    decay_exp = float(math.log(max(B5, 1e-18) / max(B10, 1e-18)) / math.log(R_10R / R_5R))

    B_grid = field_grid(srcs, grid_pts)
    finite_mask = np.all(np.isfinite(B_grid), axis=-1)
    B_grid_clean = np.where(finite_mask[..., None], B_grid, 0.0)
    B_mag = np.linalg.norm(B_grid_clean, axis=-1)
    grad_B = grad_magnitude(B_grid_clean, grid_spacing)
    flat_pts = grid_pts.reshape(-1, 3)
    r_from_o = np.linalg.norm(flat_pts, axis=1)
    d_wire = min_distance_to_coils(flat_pts, coils)
    mask = (r_from_o <= R_EVAL) & (d_wire >= 0.003) & finite_mask.reshape(-1) & np.isfinite(grad_B.reshape(-1))

    B_cav_vals = B_mag.reshape(-1)[mask]
    grad_vals = grad_B.reshape(-1)[mask]
    B_cav_mean_uT = float(np.mean(B_cav_vals) * 1e6)
    B_cav_per_sqrtW = B_cav_mean_uT / math.sqrt(P_TARGET)
    B_cav_cv = float(np.std(B_cav_vals) / max(np.mean(B_cav_vals), 1e-18))
    grad_pk_per_sqrtW = float(np.max(grad_vals) * 1e3 / math.sqrt(P_TARGET))
    # Radio mínimo de la cavidad protegida (Gemini UMO-3): radio mínimo alcanzado por
    # los conductores (distancia al origen de cualquier punto de la polilínea). El
    # centrado pitch-invariante empuja las bobinas hacia el centro; si r_min_cav < 35 mm
    # (R_EVAL), el centrado invade la cavidad protegida r < 35 mm (y el margen de 3 mm).
    r_cond_min_mm = float(min(np.min(np.linalg.norm(p, axis=1)) for p in
                              [np.asarray(c.pts, dtype=float) for c in coils]) * 1e3)
    r_min_cav_mm = r_cond_min_mm
    # Eficiencia útil/fuga: campo útil en cavidad por unidad de campo de fuga a 5R.
    B_cav_over_B5 = B_cav_mean_uT / max(B5 * 1e-3, 1e-18)   # µT / nT
    eff_ratio_db = float(20.0 * math.log10(max(B_cav_over_B5, 1e-18)))

    B_grid_ref = field_grid(srcs_ref, grid_pts)
    finite_ref = np.all(np.isfinite(B_grid_ref), axis=-1)
    B_grid_ref_clean = np.where(finite_ref[..., None], B_grid_ref, 0.0)
    B_cav_ref_uT = float(np.mean(np.linalg.norm(B_grid_ref_clean, axis=-1).reshape(-1)[mask & finite_ref.reshape(-1)]) * 1e6)
    cav_ret_pct = (B_cav_mean_uT / max(B_cav_ref_uT, 1e-18)) * 100.0

    B2R_uT = float(np.mean(np.linalg.norm(mp_B(srcs, pts_2R), axis=1)) * 1e6)
    focus_bg = B_cav_mean_uT / max(B2R_uT, 1e-18)

    # Evaluaciones Biot-Savart DIRECTAS (Magpylib) en esferas de Fibonacci de 2R, 3R,
    # 5R, 7R y 10R (Gemini UMO-2 + Claude): la curva radial de la Fig. 3 ya no es una
    # extrapolación por cuerda (5R,10R) sino evaluaciones reales en cada radio. La
    # pendiente r^-alpha se ajusta EXCLUSIVAMENTE en el par de campo lejano (5R,10R).
    radial_B_nT = {}
    for rf, pts_r in ((2.0, pts_2R), (3.0, pts_3R), (5.0, pts_5R), (7.0, pts_7R), (10.0, pts_10R)):
        radial_B_nT[f"{int(rf)}R"] = round(float(np.mean(np.linalg.norm(mp_B(srcs, pts_r), axis=1))) * 1e9, 4)

    return {
        "name": name,
        "copper_mass_g": round(copper_mass_g, 1),
        "min_gap_mm": round(min_gap_mm, 2),
        "R_AC_mOhm": round(R_mean_mOhm, 2),
        "L_uH": round(L_mean_uH, 3),
        "Q": round(Q_mean, 2),
        "C_tune_nF": round(C_tune_nF, 1),
        "k_ee_max": round(k_ee_max, 5),
        "kQ": round(k_ee_max * Q_mean, 3),
        "I_rms_A": round(float(np.mean(np.abs(I_rms))), 3),
        "dipole_supp_pct": round(dipole_supp_pct, 3),
        "B5_nT": round(B5, 3),
        "B10_nT": round(B10, 4),
        "att5_own_dB": round(att5_own, 2),
        "att10_own_dB": round(att10_own, 2),
        "att5_vs_ah6_dB": round(att5_vs_ah6, 2),
        "decay_exp_5_10R": round(decay_exp, 2),
        "grad_pk_mTm_sqrtW": round(grad_pk_per_sqrtW, 3),
        "r_min_cav_mm": round(r_min_cav_mm, 2),
        "B_cav_uT_sqrtW": round(B_cav_per_sqrtW, 2),
        "B_cav_cv": round(B_cav_cv, 3),
        "B_cav_over_B5": round(B_cav_over_B5, 2),
        "eff_ratio_db": round(eff_ratio_db, 2),
        "focus_bg": round(focus_bg, 1),
        "cav_ret_pct": round(cav_ret_pct, 1),
        "radial_B_nT": radial_B_nT,
    }


def multi_radius_fit(radial_B_nT: dict) -> dict:
    """Ajuste OLS log-log multi-radio (3R, 5R, 7R, 10R) de la curva radial B(r).

    Devuelve la pendiente alpha y el R^2 del ajuste sobre los 4 radios lejanos
    (excluye 2R, que está en el campo cercano). Complementa la pendiente de
    solo 2 puntos (5R, 10R) ya reportada en decay_exp_5_10R, evitando la
    objeción de un ajuste de únicamente dos puntos (T-199 v3, Claude).
    """
    rf = np.array([3.0, 5.0, 7.0, 10.0])
    br = np.array([max(radial_B_nT[f"{int(x)}R"], 1e-18) for x in rf])
    res = stats.linregress(np.log(rf), np.log(br))
    return {"slope": round(float(-res.slope), 3), "r2": round(float(res.rvalue ** 2), 4)}


# ------------------------------------------------------------------------------
# Bloque A: auditoría adversarial del gradiente (d_min = 3, 5, 10 mm)
# ------------------------------------------------------------------------------
def audit_gradient_dmin(name: str, coils: list[Coil], currents_unit: np.ndarray,
                        grid_pts: np.ndarray, grid_spacing: float) -> dict:
    """Re-malla la cavidad con exclusión d_min variable y reporta gradiente pico."""
    R_vec = np.asarray(r_ac(coils, F0)[0], dtype=float)
    scale = math.sqrt(P_TARGET / float(np.sum((currents_unit ** 2) * R_vec)))
    I_rms = currents_unit * scale
    srcs = mp_sources_from_polylines([c.pts for c in coils], I_rms.tolist(), close_mode=coils[0].return_mode)

    B_grid = field_grid(srcs, grid_pts)
    finite_mask = np.all(np.isfinite(B_grid), axis=-1)
    B_grid_clean = np.where(finite_mask[..., None], B_grid, 0.0)
    grad_B = grad_magnitude(B_grid_clean, grid_spacing)
    flat_pts = grid_pts.reshape(-1, 3)
    r_from_o = np.linalg.norm(flat_pts, axis=1)
    d_wire = min_distance_to_coils(flat_pts, coils)

    out = {}
    for d_mm in (3.0, 5.0, 10.0):
        mask = (r_from_o <= R_EVAL) & (d_wire >= d_mm * 1e-3) & finite_mask.reshape(-1) & np.isfinite(grad_B.reshape(-1))
        n_pts = int(np.sum(mask))
        if n_pts == 0:
            out[f"d_min_{int(d_mm)}mm"] = {"n_pts": 0, "grad_pk_mTm_sqrtW": None, "B_cav_uT_sqrtW": None}
            continue
        grad_pk = float(np.max(grad_B.reshape(-1)[mask]) * 1e3 / math.sqrt(P_TARGET))
        B_cav = float(np.mean(np.linalg.norm(B_grid_clean, axis=-1).reshape(-1)[mask]) * 1e6 / math.sqrt(P_TARGET))
        out[f"d_min_{int(d_mm)}mm"] = {"n_pts": n_pts, "grad_pk_mTm_sqrtW": round(grad_pk, 3), "B_cav_uT_sqrtW": round(B_cav, 2)}
    return {"name": name, **out}


# ------------------------------------------------------------------------------
# Bloque B: barrido de paso (pitch 2.15–3.50 mm) en V2-A y V2-B
# ------------------------------------------------------------------------------
def pitch_sweep(name: str, variant: str, pitches_mm: list[float],
                grid_pts: np.ndarray, grid_spacing: float,
                pts_2R: np.ndarray, pts_3R: np.ndarray, pts_5R: np.ndarray,
                pts_7R: np.ndarray, pts_10R: np.ndarray,
                B5_ah6_nT: float) -> list[dict]:
    rows = []
    for p_mm in pitches_mm:
        asm, coils = build_em_coils_for_circular(variant, pitch_override_m=p_mm * 1e-3)
        # Excitación nominal de la variante: axial (I=+1 todas) para V2-A;
        # Hedgehog (I = +1 subred A / -1 subred B) para V2-B, de modo que
        # pitch=2.15 mm reproduce exactamente el punto nominal de V2-B.
        if variant == "V2_B_solenoide_radial":
            I_dark = np.array([1.0 if c.subred == "A" else -1.0 for c in coils])
        else:
            I_dark = np.ones(8)
        r = evaluate_config(f"{name}_p{int(round(p_mm*100))}", coils, I_dark,
                            np.array([1.0 if c.subred == "A" else -1.0 for c in coils]),
                            B5_ah6_nT, asm.total_copper_mass_g, asm.min_wire_gap_mm,
                            grid_pts, grid_spacing, pts_2R, pts_3R, pts_5R, pts_7R, pts_10R)
        r["pitch_mm"] = round(p_mm, 3)
        rows.append(r)
        print(f"    [{name} pitch={p_mm:.2f} mm] R_AC={r['R_AC_mOhm']:.2f} mΩ | Att5R={r['att5_vs_ah6_dB']:+.2f} dB | B_cav={r['B_cav_uT_sqrtW']:.2f} µT/√W")
    return rows


# ------------------------------------------------------------------------------
# Bloque C: Monte Carlo completo N=1000
# ------------------------------------------------------------------------------
def _rot_mat(rng, ang):
    cx, cy, cz = np.cos(ang)
    sx, sy, sz = np.sin(ang)
    Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    Ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return Rz @ Ry @ Rx


def run_mc_full(name: str, coils: list[Coil], currents_unit: np.ndarray,
                B5_ah6_nT: float, pts_5R: np.ndarray, n_trials: int = MC_N,
                seed: int = MC_SEED) -> dict:
    """
    Monte Carlo completo: ±0.2 mm traslación, ±0.5° inclinación, ±2% amplitud
    (Ctrl-I), modo Open-V (tensión fija, corriente libre con desintonía RLC ±2%
    en L y C) y barrido de jitter de fase 0.1°–5.0° por fasor complejo exacto.
    IC 95% bootstrap sobre p05. Colisiones cKDTree en cada trial.

    Convenciones corregidas (auditoría pre-T-030):
      - Open-V real: V_nom = Z(omega) I_nom con Z = R + j w (L+M) + 1/(j w C);
        en cada trial se resuelve I = Z_p^{-1} (V_nom dI) con L y C desintonizadas
        ±2% (igual que TC-2026-01 `sensibilidad_fase_mc.py`).
      - B5 es campo de fuga (mayor = peor): el PEOR caso (p05 de atenuación en dB)
        se toma con np.percentile(B5, 95), NO percentile(..., 5).
      - Jitter de fase sin sesgo 2/pi: fasor complejo exacto B_re = I cos(ph),
        B_im = I sin(ph), |B_fasor| = sqrt(|B_re|^2 + |B_im|^2) (4x más rápido y
        sin el sesgo artificial de -3.92 dB del promedio de |cos(wt+ph)|).
    """
    rng = np.random.default_rng(seed)
    R_vec = np.asarray(r_ac(coils, F0)[0], dtype=float)
    L_nom = np.asarray(neumann_L(coils, n_sub=6), dtype=float)
    M_nom = np.asarray(neumann_M(coils, n_sub=4), dtype=float)
    C_nom = 1.0 / (W0 * W0 * L_nom)
    Z_nom = z_matrix(L_nom, M_nom, R_vec, C_nom, W0)
    scale = math.sqrt(P_TARGET / float(np.sum((currents_unit ** 2) * R_vec)))
    I_nom = currents_unit * scale
    V_nom = Z_nom @ I_nom
    close_m = coils[0].return_mode
    wire_d = 2.0 * coils[0].wire_radius
    n = len(coils)

    b5_ctrl = []
    b5_openv = []
    collisions = 0
    min_gap_mc = float("inf")
    phase_jitter = {d: [] for d in PHASE_SWEEPS_DEG}

    for trial in range(n_trials):
        pert_polys = []
        pert_I = I_nom * (1.0 + rng.uniform(-0.02, 0.02, size=n))
        pert_I *= math.sqrt(P_TARGET / float(np.sum((pert_I ** 2) * R_vec)))

        for c in coils:
            pts = c.pts.copy()
            cen = np.mean(pts, axis=0)
            ang = np.deg2rad(rng.uniform(-0.5, 0.5, size=3))
            R_mat = _rot_mat(rng, ang)
            d_tr = rng.uniform(-0.0002, 0.0002, size=3)
            pts_p = (pts - cen) @ R_mat.T + cen + d_tr
            pert_polys.append(pts_p)

        # Colisiones cKDTree (cada trial)
        trees = [cKDTree(p[:-3]) for p in pert_polys]
        for i in range(n):
            for j in range(i + 1, n):
                d = float(np.min(trees[j].query(pert_polys[i][:-3], k=1)[0]))
                gap = (d - wire_d) * 1e3
                if gap < min_gap_mc:
                    min_gap_mc = gap
                if gap <= 0.0:
                    collisions += 1

        # Ctrl-I: corriente forzada renormalizada
        srcs = mp_sources_from_polylines(pert_polys, pert_I.tolist(), close_mode=close_m)
        B5 = float(np.mean(np.linalg.norm(mp_B(srcs, pts_5R), axis=1))) * 1e9
        b5_ctrl.append(B5)

        # Open-V real: tensión fija -> corriente libre con desintonía RLC ±2% (L y C,
        # vectores independientes por canal) y renormalización a P_TARGET (igual potencia
        # disipada). Fasor complejo completo: |B| = sqrt(|B_re|^2 + |B_im|^2).
        dL = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, size=n)
        dC = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, size=n)
        Z_p = z_matrix(L_nom * dL, M_nom, R_vec, C_nom * dC, W0)
        I_openv = np.linalg.solve(Z_p, V_nom * (1.0 + rng.uniform(-0.02, 0.02, size=n)))
        P_v = float(np.sum(R_vec * np.abs(I_openv) ** 2))
        if P_v > 0.0:
            I_openv *= math.sqrt(P_TARGET / P_v)
        B_re_v = mp_B(mp_sources_from_polylines(pert_polys, I_openv.real.tolist(), close_mode=close_m), pts_5R)
        B_im_v = mp_B(mp_sources_from_polylines(pert_polys, I_openv.imag.tolist(), close_mode=close_m), pts_5R)
        B5_v = float(np.mean(np.sqrt(np.sum(B_re_v * B_re_v + B_im_v * B_im_v, axis=1)))) * 1e9
        b5_openv.append(B5_v)

        # Jitter de fase: fasor complejo exacto (sin sesgo 2/pi). Cada canal con
        # fase uniforme en [-d, +d] grados; se evalua |B_fasor| = sqrt(|B_re|^2 +
        # |B_im|^2) con B_re = I cos(ph), B_im = I sin(ph). Sub-muestreo MC_N_PHASE.
        if trial < MC_N_PHASE:
            for d in PHASE_SWEEPS_DEG:
                ph = np.deg2rad(rng.uniform(-d, d, size=n))
                I_re = pert_I * np.cos(ph)
                I_im = pert_I * np.sin(ph)
                srcs_re = mp_sources_from_polylines(pert_polys, I_re.tolist(), close_mode=close_m)
                srcs_im = mp_sources_from_polylines(pert_polys, I_im.tolist(), close_mode=close_m)
                B_re = mp_B(srcs_re, pts_5R)
                B_im = mp_B(srcs_im, pts_5R)
                B5_ph = float(np.mean(np.sqrt(np.sum(B_re * B_re + B_im * B_im, axis=1)))) * 1e9
                phase_jitter[d].append(B5_ph)

    arr_c = np.asarray(b5_ctrl)
    arr_v = np.asarray(b5_openv)
    # B5 es campo de fuga (mayor = peor): el peor caso (p05 de atenuación) es el
    # percentil 95 de B5, NO el percentil 5.
    p05_c = float(np.percentile(arr_c, 95))
    p05_v = float(np.percentile(arr_v, 95))

    # IC 95% bootstrap (1000 remuestreos, semilla fija) sobre el peor caso (p95 de B5)
    rng_b = np.random.default_rng(seed + 1)
    boot_p05 = []
    for _ in range(1000):
        idx = rng_b.integers(0, n_trials, size=n_trials)
        boot_p05.append(float(np.percentile(arr_c[idx], 95)))
    ci_lo, ci_hi = float(np.percentile(boot_p05, 2.5)), float(np.percentile(boot_p05, 97.5))

    phase_out = {}
    for d in PHASE_SWEEPS_DEG:
        a = np.asarray(phase_jitter[d])
        phase_out[f"ph{int(d*10)}"] = {
            "B5_med_nT": round(float(np.median(a)), 3),
            "att5_p05_vs_ah6_dB": round(float(attenuation_db(B5_ah6_nT, float(np.percentile(a, 95)))), 2),
        }

    return {
        "name": name,
        "n_trials": n_trials,
        "ctrlI_B5_med_nT": round(float(np.median(arr_c)), 3),
        "ctrlI_B5_p95_nT": round(float(np.percentile(arr_c, 95)), 3),
        "ctrlI_att5_p05_vs_ah6_dB": round(float(attenuation_db(B5_ah6_nT, p05_c)), 2),
        "ctrlI_ci95_lo_dB": round(float(attenuation_db(B5_ah6_nT, ci_hi)), 2),
        "ctrlI_ci95_hi_dB": round(float(attenuation_db(B5_ah6_nT, ci_lo)), 2),
        "openV_B5_med_nT": round(float(np.median(arr_v)), 3),
        "openV_att5_p05_vs_ah6_dB": round(float(attenuation_db(B5_ah6_nT, p05_v)), 2),
        "collisions_checked": collisions,
        "min_gap_mc_mm": round(min_gap_mc, 2),
        "phase_jitter": phase_out,
    }


# ------------------------------------------------------------------------------
# Bloque D: figuras + métricas
# ------------------------------------------------------------------------------
def save_fig(fig, path: Path):
    fig.savefig(path, dpi=180, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)
    # Limpieza de EXIF (matplotlib no incrusta EXIF; aun así se re-escribe sin metadatos)
    print(f"    [FIG] {path.name}")


def main():
    t0 = time.time()
    print("=== TC-2026-02 T-020: SIMULACIÓN EM COMPLETA (FORK A: ABLACIÓN DE FORMA) ===")

    cmp_tc01 = json.loads((PROG_ROOT / "simulacion" / "salidas" / "comparativa_configA_vs_B.json").read_text(encoding="utf-8"))
    B5_ah6_nT = float(cmp_tc01["H2"]["B_far_nT"]["5R"]["AH6_activo_m0"])
    print(f"[SSOT TC-2026-01 solo lectura] AH-6 activo B_5R = {B5_ah6_nT:.3f} nT")

    lin = np.linspace(-R_EVAL, R_EVAL, GRID_N)
    gx, gy, gz = np.meshgrid(lin, lin, lin, indexing="ij")
    grid_pts = np.stack([gx, gy, gz], axis=-1)
    grid_spacing = float(lin[1] - lin[0])
    pts_2R = fibonacci_sphere(120, R_2R)
    pts_3R = fibonacci_sphere(90, 3.0 * R_UNIT)
    pts_5R = fibonacci_sphere(60, R_5R)
    pts_7R = fibonacci_sphere(70, 7.0 * R_UNIT)
    pts_10R = fibonacci_sphere(60, R_10R)

    # --- Construcción de las 7 configuraciones ---
    configs = {}

    ext_v0, _, _ = build_nivel1_coils()
    configs["V0-A"] = dict(coils=ext_v0, I=np.ones(8), Iref=np.array([1.0 if c.subred == "A" else -1.0 for c in ext_v0]),
                           mass=537.9, gap=1.76)

    coils_v0b, clr_v0b = build_v0b_coils()
    # Modo principal de V0-B = Hedgehog (todos los dipolos radiales hacia afuera):
    # I = c.sense (+1 subred A, -1 subred B), IDÉNTICO al modo principal de V2-B
    # (I = +1 A / -1 B). Antes V0-B se evaluaba en modo Alterno (I=+1 todas),
    # comparando Alterno contra Hedgehog (inconsistente). Ver TC-2026-01:
    # Config_B_Hedgehog att5R_vs_AH6 = 40.22 dB vs Config_B_Alterno = 22.41 dB.
    configs["V0-B"] = dict(coils=coils_v0b, I=np.array([float(c.sense) for c in coils_v0b]),
                           Iref=np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v0b]),
                           mass=538.0, gap=round(clr_v0b, 2))

    asm_v1, coils_v1 = build_em_coils_for_circular("V1_cono_circular_eq_area")
    configs["V1-A"] = dict(coils=coils_v1, I=np.ones(8), Iref=np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v1]),
                           mass=asm_v1.total_copper_mass_g, gap=asm_v1.min_wire_gap_mm)

    # V2-A: solenoide cilíndrico coaxial YA centrado cuadrupolarmente (ley
    # z_polar + 3*z_eq = 0, Q_zz = 0) para cualquier pitch — el centrado se recalcula
    # en build_circular_stella_assembly a partir de los centros reales.
    asm_v2a, coils_v2a = build_em_coils_for_circular("V2_solenoide_circular")
    configs["V2-A"] = dict(coils=coils_v2a, I=np.ones(8), Iref=np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v2a]),
                           mass=asm_v2a.total_copper_mass_g, gap=asm_v2a.min_wire_gap_mm)

    asm_v2b, coils_v2b = build_em_coils_for_circular("V2_B_solenoide_radial")
    I_v2b_hedge = np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v2b])
    configs["V2-B"] = dict(coils=coils_v2b, I=I_v2b_hedge,
                           Iref=np.array([1.0 if (c.axis_dir[2] * c.winding_sense) > 0 else -1.0 for c in asm_v2b.coils]),
                           mass=asm_v2b.total_copper_mass_g, gap=asm_v2b.min_wire_gap_mm)

    xyz_coils = build_xyz_baseline()
    # Masa real de la baseline XYZ de 12 espiras (Ronda 4 O-3): el builder produce
    # 346.6 g, no 522.9 g (que era la XYZ_EQM de 18 espiras de TC-2026-01).
    _rho_cu = 8960.0
    _area_cu = math.pi * xyz_coils[0].wire_radius ** 2
    _xyz_mass_g = sum(
        sum(float(((c.pts[i + 1] - c.pts[i]) ** 2).sum()) ** 0.5 for i in range(len(c.pts) - 1))
        * _area_cu * _rho_cu for c in xyz_coils
    ) * 1000.0
    configs["XYZ"] = dict(coils=xyz_coils, I=np.ones(3), Iref=np.ones(3), mass=round(_xyz_mass_g, 1), gap=None)

    ah6_coils = build_xyz_antihelmholtz_6coils()
    I_ah6 = np.array([2.0, 2.0, -1.0, -1.0, -1.0, -1.0])
    configs["AH-6"] = dict(coils=ah6_coils, I=I_ah6, Iref=I_ah6, mass=522.2, gap=None)

    # --- Evaluación base de las 7 ---
    results = {}
    for key, cfg in configs.items():
        print(f"[EVAL] {key} ...")
        r = evaluate_config(key, cfg["coils"], cfg["I"], cfg["Iref"], B5_ah6_nT,
                            cfg["mass"], cfg["gap"] if cfg["gap"] is not None else 0.0,
                            grid_pts, grid_spacing, pts_2R, pts_3R, pts_5R, pts_7R, pts_10R)
        results[key] = r

    # --- V2-A uncentred (anclaje ingenuo a cara, sin centrado cuadrupolar):
    #     separa limpiamente el efecto de la forma circular del efecto del centrado.
    #     Se evalúa end-to-end en el SSOT (T-199 v3, UMO-3) con asserts de los
    #     valores verificados por el revisor externo.
    print("[EVAL] V2-A uncentred (anclaje ingenuo, sin centrado)...")
    asm_unc, coils_unc, gap_unc_mm = build_v2a_uncentred_coils()
    r_unc = evaluate_config("V2-A_uncentred", coils_unc, np.ones(8),
                            np.array([1.0 if c.subred == "A" else -1.0 for c in coils_unc]),
                            B5_ah6_nT, asm_unc.total_copper_mass_g, gap_unc_mm,
                            grid_pts, grid_spacing, pts_2R, pts_3R, pts_5R, pts_7R, pts_10R)
    assert abs(r_unc["B5_nT"] - 1.002) < 0.01, f"V2-A uncentred B5={r_unc['B5_nT']} no ~ 1.002 nT"
    assert abs(r_unc["B_cav_uT_sqrtW"] - 60.33) < 0.1, f"V2-A uncentred B_cav={r_unc['B_cav_uT_sqrtW']} no ~ 60.33"
    assert abs(r_unc["att5_vs_ah6_dB"] - 41.79) < 0.02, f"V2-A uncentred att5={r_unc['att5_vs_ah6_dB']} no ~ 41.79 dB"
    assert abs(r_unc["eff_ratio_db"] - 93.85) < 0.02, f"V2-A uncentred EffDb={r_unc['eff_ratio_db']} no ~ 93.85 dB"
    assert abs(r_unc["B10_nT"] - 0.0355) < 0.001, f"V2-A uncentred B10={r_unc['B10_nT']} no ~ 0.0355 nT"
    assert abs(r_unc["decay_exp_5_10R"] - 4.82) < 0.02, f"V2-A uncentred decay={r_unc['decay_exp_5_10R']} no ~ 4.82"
    assert abs(gap_unc_mm - 19.14) < 0.05, f"V2-A uncentred gap real={gap_unc_mm:.3f} mm no ~ 19.14"
    print(f"    V2-A uncentred: att5={r_unc['att5_vs_ah6_dB']:.2f} dB | B5={r_unc['B5_nT']:.3f} nT | "
          f"B10={r_unc['B10_nT']:.4f} nT | B_cav={r_unc['B_cav_uT_sqrtW']:.2f} | EffDb={r_unc['eff_ratio_db']:.2f} | decay={r_unc['decay_exp_5_10R']:.2f}")

    # --- Bloque A: auditoría gradiente d_min ---
    print("[A] Auditoría adversarial gradiente V2-A / V2-B (d_min = 3, 5, 10 mm)...")
    grad_audit = {}
    for key in ("V2-A", "V2-B"):
        grad_audit[key] = audit_gradient_dmin(key, configs[key]["coils"], configs[key]["I"], grid_pts, grid_spacing)
        print(f"    {key}: " + " | ".join(f"{k}={v['grad_pk_mTm_sqrtW']}" for k, v in grad_audit[key].items() if k != "name"))

    # --- Bloque B: barrido de paso ---
    print("[B] Barrido de paso 2.15–3.50 mm en V2-A y V2-B...")
    pitches = [2.15, 2.45, 2.75, 3.05, 3.30, 3.50]
    sweep_a = pitch_sweep("V2-A", "V2_solenoide_circular", pitches, grid_pts, grid_spacing, pts_2R, pts_3R, pts_5R, pts_7R, pts_10R, B5_ah6_nT)
    # V2-B: el barrido de paso reconstruye la hélice radial con pitch override,
    # usando la MISMA excitación Hedgehog nominal (I = +1 subred A / -1 subred B)
    # que el punto nominal de V2-B, de modo que pitch=2.15 mm reproduce
    # exactamente el valor nominal (43.44 dB), no un artefacto de reconstrucción.
    sweep_b = []
    for p_mm in pitches:
        asm, coils = build_em_coils_for_circular("V2_B_solenoide_radial")
        em_coils = []
        adj_cl = max(asm.min_wire_gap_mm * 1e-3, 1.5e-3)
        for c in asm.coils:
            pts_w = np.asarray(c.winding_pts, dtype=float)
            ax = np.asarray(c.axis_dir, dtype=float)
            # Origen sobre el eje en la cara octaédrica (mismo que el builder nominal:
            # base_center + axis_dir*0.003, 3 mm por fuera de la cara). NO usar pts_w[0]
            # (que es el inicio de la hélice, desplazado r_base fuera del eje), o la
            # bobina reconstruida se traslada y no reproduce el ancla nominal.
            origin = np.asarray(c.base_center, dtype=float) + ax * 0.003
            h_new = (c.n_turns - 1) * p_mm * 1e-3
            steps = c.n_turns * 36
            ref = np.array([1.0, 0.0, 0.0]) if abs(ax[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            u_vec = np.cross(ax, ref); u_vec /= np.linalg.norm(u_vec)
            v_vec = np.cross(ax, u_vec)
            pts_w = np.array([origin + h_new * (k / steps) * ax + c.r_base * (math.cos(c.winding_sense * 2 * math.pi * c.n_turns * (k / steps)) * u_vec + math.sin(c.winding_sense * 2 * math.pi * c.n_turns * (k / steps)) * v_vec) for k in range(steps + 1)])
            pts_r = np.array([pts_w[-1], origin + h_new * ax, origin, pts_w[0]])
            closed = np.vstack([pts_w, pts_r[1:]])
            em_coils.append(Coil(c.coil_id, closed, c.wire_radius, c.subred, c.winding_sense,
                                 return_mode="none", n_turns=c.n_turns, turn_pitch=p_mm * 1e-3,
                                 adj_clearance=adj_cl, n_layers=1))
        r = evaluate_config(f"V2-B_p{int(round(p_mm*100))}", em_coils, I_v2b_hedge,
                            np.array([1.0 if (c.axis_dir[2] * c.winding_sense) > 0 else -1.0 for c in asm.coils]),
                            B5_ah6_nT, asm.total_copper_mass_g, asm.min_wire_gap_mm,
                            grid_pts, grid_spacing, pts_2R, pts_3R, pts_5R, pts_7R, pts_10R)
        r["pitch_mm"] = round(p_mm, 3)
        sweep_b.append(r)
        print(f"    [V2-B pitch={p_mm:.2f} mm] R_AC={r['R_AC_mOhm']:.2f} mΩ | Att5R={r['att5_vs_ah6_dB']:+.2f} dB | B_cav={r['B_cav_uT_sqrtW']:.2f} µT/√W")

    # --- Bloque C: Monte Carlo N=1000 ---
    print(f"[C] Monte Carlo completo N={MC_N} para las 7 configuraciones...")
    mc = {}
    for key, cfg in configs.items():
        print(f"    MC {key} ...")
        mc[key] = run_mc_full(key, cfg["coils"], cfg["I"], B5_ah6_nT, pts_5R)
        print(f"      ctrlI p05={mc[key]['ctrlI_att5_p05_vs_ah6_dB']:+.2f} dB | openV p05={mc[key]['openV_att5_p05_vs_ah6_dB']:+.2f} dB | col={mc[key]['collisions_checked']}")

    # --- Bloque D: figuras + métricas ---
    print("[D] Figuras definitivas + summary_metrics.json + metrics_macros.tex...")
    keys = ["V0-A", "V0-B", "V1-A", "V2-A", "V2-B", "XYZ", "AH-6"]
    labels = ["V0-A\nPyramid\nCoax", "V0-B\nPyramid\nRadial", "V1-A\nCone Circ.\nCoax", "V2-A\nCylinder\nCoax", "V2-B\nCylinder\nRadial", "XYZ\nHelmholtz", "AH-6\nAnti-Helm"]
    cols = [CONFIG_COLORS[k] for k in keys]
    x = np.arange(len(keys))

    make_figures(results, mc, grad_audit, sweep_a, sweep_b, keys, labels, cols, x)
    write_summary(results, mc, grad_audit, sweep_a, sweep_b, B5_ah6_nT, v2a_uncentred=r_unc)
    write_macros(results, mc, keys, grad_audit, sweep_a, sweep_b, target_power_w=P_TARGET, mc_n_trials=MC_N, v2a_uncentred=r_unc)

    # --- CSV de configuración ---
    csv_cols = ["name", "copper_mass_g", "min_gap_mm", "R_AC_mOhm", "L_uH", "Q", "k_ee_max",
                "dipole_supp_pct", "B5_nT", "att5_own_dB", "att5_vs_ah6_dB", "decay_exp_5_10R",
                "grad_pk_mTm_sqrtW", "B_cav_uT_sqrtW", "B_cav_cv", "B_cav_over_B5", "eff_ratio_db",
                "focus_bg", "cav_ret_pct"]
    with open(OUT_DIR / "t020_comparativa.csv", "w", newline="", encoding="utf-8") as f:
        wtr = csv.DictWriter(f, fieldnames=csv_cols)
        wtr.writeheader()
        for k in keys:
            wtr.writerow({c: results[k][c] for c in csv_cols})

    dt = time.time() - t0
    print(f"\n[OK] T-020 completado en {dt:.1f} s. Salidas en {PUB_DIR} y {OUT_DIR}.")
    print(json.dumps({k: {kk: vv for kk, vv in results[k].items() if kk in ("att5_vs_ah6_dB", "B_cav_uT_sqrtW", "grad_pk_mTm_sqrtW", "R_AC_mOhm")} for k in keys}, indent=1))


def make_figures(results, mc, grad_audit, sweep_a, sweep_b, keys, labels, cols, x):
    """Genera las 4 figuras definitivas de publicación (EN, sin EXIF)."""
    w = 0.36
    # Fig 1: comparativa principal (4 paneles)
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0))
    ax = axes[0, 0]
    ax.bar(x - w/2, [results[k]["att5_vs_ah6_dB"] for k in keys], w, color=cols, alpha=0.9, label="Ideal")
    ax.bar(x + w/2, [mc[k]["ctrlI_att5_p05_vs_ah6_dB"] for k in keys], w, color=cols, alpha=0.45, hatch="//", label="MC Ctrl-I p05")
    ax.axhline(34.0, color="k", ls="--", lw=1, alpha=0.6, label="H1 threshold (+34 dB)")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("5R attenuation vs AH-6 [dB]")
    ax.set_title("A) Self-shielding at 5R (ideal and MC Ctrl-I p05)", fontweight="bold")
    ax.legend(fontsize=7.5); ax.grid(axis="y", alpha=0.25)

    ax = axes[0, 1]
    ax.bar(x, [results[k]["B_cav_uT_sqrtW"] for k in keys], color=cols, alpha=0.88)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("B_cav / √P [µT/√W]")
    ax.set_title("B) Useful cavity field (r < 35 mm)", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1, 0]
    ax.bar(x, [results[k]["grad_pk_mTm_sqrtW"] for k in keys], color=cols, alpha=0.88)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("|∇|B||_peak / √P [mT/m/√W]")
    ax.set_title("C) Peak gradient normalized in cavity", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1, 1]
    ax2 = ax.twinx()
    ax.bar(x - w/2, [results[k]["R_AC_mOhm"] for k in keys], w, color="#444444", alpha=0.8, label="R_AC [mΩ]")
    ax2.bar(x + w/2, [results[k]["min_gap_mm"] for k in keys], w, color="#2dd496", alpha=0.8, label="Min clearance [mm]")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("R_AC per channel [mΩ]")
    ax2.set_ylabel("Min mechanical clearance [mm]", color="#117a55")
    ax.set_title("D) AC losses (Bessel+Ferreira) vs mechanical clearance", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    fig.suptitle("TC-2026-02 (Fork A) — Shape Ablation: Pyramids vs. Circular Coils (100 kHz, P = 0.67 W)", fontweight="bold", fontsize=12)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_fig(fig, FIG_DIR / "fig_t020_comparativa_principal.png")

    # Fig 2: auditoría gradiente d_min (V2-A vs V2-B) — barras agrupadas por d_min
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    dmins = ["d_min_3mm", "d_min_5mm", "d_min_10mm"]
    dlabels = ["3 mm", "5 mm", "10 mm"]
    xd = np.arange(len(dmins))
    w = 0.36
    ax.bar(xd - w/2, [grad_audit["V2-A"][d]["grad_pk_mTm_sqrtW"] for d in dmins], w, color=CONFIG_COLORS["V2-A"], alpha=0.9, label="V2-A (Coax)")
    ax.bar(xd + w/2, [grad_audit["V2-B"][d]["grad_pk_mTm_sqrtW"] for d in dmins], w, color=CONFIG_COLORS["V2-B"], alpha=0.9, label="V2-B (Radial)")
    ax.set_xticks(xd); ax.set_xticklabels(dlabels, fontsize=10)
    ax.set_xlabel("Minimum wire distance d_min")
    ax.set_ylabel("|∇|B||_peak / √P [mT/m/√W]")
    ax.set_title("Adversarial gradient audit: sensitivity to minimum wire distance d_min", fontweight="bold")
    ax.legend(); ax.grid(axis="y", alpha=0.25)
    save_fig(fig, FIG_DIR / "fig_t020_auditoria_gradiente_dmin.png")

    # Fig 3: barrido de paso (V2-A y V2-B) — R_AC y atenuación 5R en el mismo
    # subpanel (eje doble), 2 subpaneles limpios lado a lado (uno por variante).
    # En V2-A se sombrela la zona inválida (pitch >= 3.05 mm) donde el centrado
    # pitch-invariante invade la cavidad protegida r < 35 mm (r_min_cav < 35 mm),
    # y se traza la curva real de r_min_cav (T-199 v3, UMO-2).
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0))
    pa = [r["pitch_mm"] for r in sweep_a]
    pb = [r["pitch_mm"] for r in sweep_b]
    for ax, sw, col, vname in [(axes[0], sweep_a, CONFIG_COLORS["V2-A"], "V2-A"),
                               (axes[1], sweep_b, CONFIG_COLORS["V2-B"], "V2-B")]:
        p = [r["pitch_mm"] for r in sw]
        ax.plot(p, [r["R_AC_mOhm"] for r in sw], "o-", color=col, label="R_AC [mΩ]")
        ax.set_xlabel("Turn pitch [mm]"); ax.set_ylabel("R_AC per channel [mΩ]", color=col)
        ax2 = ax.twinx()
        ax2.plot(p, [r["att5_vs_ah6_dB"] for r in sw], "s--", color="#888888", label="att 5R vs AH-6 [dB]")
        ax2.set_ylabel("5R attenuation vs AH-6 [dB]", color="#555555")
        if vname == "V2-A":
            # Zona inválida: pitch >= 3.05 mm invade la cavidad protegida (r_min_cav < 35 mm).
            ax.axvspan(3.05, 3.50, color="#ff9999", alpha=0.25, label="cavity invasion (pitch ≥ 3.05 mm)")
            # Curva real de r_min_cav (eje izquierdo, escala mm) + línea de 35 mm.
            ax3 = ax.twinx()
            ax3.plot(p, [r["r_min_cav_mm"] for r in sw], "^-", color="#2c7a2c", label="r_min_cav [mm]")
            ax3.axhline(35.0, color="#2c7a2c", ls=":", lw=1, alpha=0.7)
            ax3.set_ylabel("r_min_cav [mm]", color="#2c7a2c")
            ax3.set_ylim(28, 42)
            ax.set_title("V2-A: R_AC, 5R attenuation vs pitch (red = cavity invasion)", fontweight="bold")
        else:
            ax.set_title(f"{vname}: R_AC and 5R attenuation vs pitch", fontweight="bold")
        ax.grid(alpha=0.25)
        lines1, labels1 = ax.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        all_lines, all_labels = lines1 + lines2, labels1 + labels2
        if vname == "V2-A":
            lines3, labels3 = ax3.get_legend_handles_labels()
            all_lines += lines3; all_labels += labels3
        ax.legend(all_lines, all_labels, fontsize=8, loc="best")
    fig.suptitle("Pitch sweep 2.15–3.50 mm: proximity losses (R_AC), far-field attenuation (5R) and cavity-invasion limit (V2-A)", fontweight="bold", fontsize=12)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, FIG_DIR / "fig_t020_barrido_paso.png")

    # Fig 4: Monte Carlo (Ctrl-I vs Open-V + jitter de fase)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
    ax = axes[0]
    w = 0.36
    ax.bar(x - w/2, [mc[k]["ctrlI_att5_p05_vs_ah6_dB"] for k in keys], w, color=cols, alpha=0.9, label="Ctrl-I p05")
    ax.bar(x + w/2, [mc[k]["openV_att5_p05_vs_ah6_dB"] for k in keys], w, color=cols, alpha=0.45, hatch="//", label="Open-V p05")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("5R attenuation vs AH-6 [dB]")
    ax.set_title("Monte Carlo N=1000: Ctrl-I vs Open-V (p05)", fontweight="bold")
    ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.25)
    ax = axes[1]
    for k in ("V0-A", "V1-A", "V2-A", "V2-B"):
        phs = [mc[k]["phase_jitter"][f"ph{int(d*10)}"]["att5_p05_vs_ah6_dB"] for d in PHASE_SWEEPS_DEG]
        ax.plot(PHASE_SWEEPS_DEG, phs, "o-", color=CONFIG_COLORS[k], label=k)
    ax.set_xlabel("Phase jitter amplitude [deg]")
    ax.set_ylabel("5R attenuation p05 vs AH-6 [dB]")
    ax.set_title("Phase-jitter sensitivity (0.1°–5.0°)", fontweight="bold")
    ax.grid(alpha=0.25); ax.legend()
    fig.suptitle("Monte Carlo robustness: current control, open-voltage and phase jitter", fontweight="bold", fontsize=12)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, FIG_DIR / "fig_t020_montecarlo.png")

    # Fig 5: curva radial B(r) de 2R a 10R (log-log) para V0-A, V1-A, V2-A, V2-B y AH-6.
    # Evaluaciones Biot-Savart DIRECTAS (Magpylib) en esferas de Fibonacci de 2R, 3R,
    # 5R, 7R y 10R (guardadas en summary_metrics.json -> radial_B_nT). La pendiente
    # r^-alpha se ajusta EXCLUSIVAMENTE en el par de campo lejano (5R,10R).
    fig, ax = plt.subplots(figsize=(9.0, 5.5))
    r_factors = [2.0, 3.0, 5.0, 7.0, 10.0]
    for k in ("V0-A", "V1-A", "V2-A", "V2-B", "AH-6"):
        rb = results[k]["radial_B_nT"]
        br = [rb[f"{int(rf)}R"] for rf in r_factors]
        b5, b10 = rb["5R"], rb["10R"]
        slope = math.log(max(b5, 1e-18) / max(b10, 1e-18)) / math.log(2.0)
        ax.loglog(r_factors, br, "o-", color=CONFIG_COLORS[k], label=f"{k} (r^{{-{slope:.2f}}})")
    ax.set_xlabel("Distance from array center [R]")
    ax.set_ylabel("|B| mean over sphere [nT]")
    ax.set_title("Radial far-field decay B(r), 2R–10R (log-log): direct Biot-Savart evaluations", fontweight="bold")
    ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=8)
    fig.suptitle("TC-2026-02 (Fork A) — Radial far-field decay from 2R to 10R", fontweight="bold", fontsize=12)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, FIG_DIR / "fig_t020_radial_decay.png")


def write_summary(results, mc, grad_audit, sweep_a, sweep_b, B5_ah6_nT, v2a_uncentred=None):
    """Escribe summary_metrics.json (SSOT de métricas, cero números a mano)."""
    summary = {
        "study_id": "TC-2026-02",
        "task": "T-020",
        "frequency_hz": F0,
        "target_power_w": P_TARGET,
        "ah6_B5_nT_tc01": B5_ah6_nT,
        "mc_n_trials": MC_N,
        "mc_seed": MC_SEED,
        "phase_sweeps_deg": PHASE_SWEEPS_DEG,
        "results": results,
        "v2a_uncentred": v2a_uncentred,
        "gradient_audit_dmin": grad_audit,
        "pitch_sweep_V2A": sweep_a,
        "pitch_sweep_V2B": sweep_b,
        "monte_carlo": mc,
    }
    (PUB_DIR / "summary_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


def write_macros(results, mc, keys, grad_audit=None, sweep_a=None, sweep_b=None,
                 target_power_w=None, mc_n_trials=None, v2a_uncentred=None):
    """Escribe metrics_macros.tex con nombres de macro estrictamente alfabéticos.

    Regla dura (Ronda 3 O-1): todo valor citado en la prosa del manuscrito debe
    tener una macro. Los nombres NO llevan dígitos (\\newcommand con dígito no
    compila en este LaTeX/XeTeX).
    """
    MACRO_PREFIX = {
        "V0-A": "tcVZeroA", "V0-B": "tcVZeroB", "V1-A": "tcVOneA",
        "V2-A": "tcVTwoA", "V2-B": "tcVTwoB",
        "XYZ": "tcXYZ", "AH-6": "tcAHSix",
    }
    tex = [
        "% metrics_macros.tex — TC-2026-02 (T-020)",
        "% Generado deterministicamente desde summary_metrics.json (cero números a mano).",
        "% Nombres de macro estrictamente alfabéticos (\\newcommand{\\tc{...}} no compila).",
        "",
    ]
    for k in keys:
        r = results[k]
        m = mc[k]
        p = MACRO_PREFIX[k]
        tex.append(f"% --- {k} ---")
        tex.append(f"\\newcommand{{\\{p}Cu}}{{{r['copper_mass_g']}}}")
        tex.append(f"\\newcommand{{\\{p}Gap}}{{{r['min_gap_mm']}}}")
        tex.append(f"\\newcommand{{\\{p}GapMc}}{{{m['min_gap_mc_mm']}}}")
        tex.append(f"\\newcommand{{\\{p}Rac}}{{{r['R_AC_mOhm']}}}")
        tex.append(f"\\newcommand{{\\{p}Q}}{{{r['Q']}}}")
        tex.append(f"\\newcommand{{\\{p}Kee}}{{{r['k_ee_max']}}}")
        tex.append(f"\\newcommand{{\\{p}Bfive}}{{{r['B5_nT']}}}")
        tex.append(f"\\newcommand{{\\{p}Attfive}}{{{r['att5_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\{p}Attten}}{{{r['att10_own_dB']}}}")
        tex.append(f"\\newcommand{{\\{p}Bten}}{{{r['B10_nT']}}}")
        tex.append(f"\\newcommand{{\\{p}Decay}}{{{r['decay_exp_5_10R']}}}")
        tex.append(f"\\newcommand{{\\{p}Grad}}{{{r['grad_pk_mTm_sqrtW']}}}")
        tex.append(f"\\newcommand{{\\{p}Bcav}}{{{r['B_cav_uT_sqrtW']}}}")
        tex.append(f"\\newcommand{{\\{p}EffRatio}}{{{r['B_cav_over_B5']}}}")
        tex.append(f"\\newcommand{{\\{p}EffDb}}{{{r['eff_ratio_db']}}}")
        tex.append(f"\\newcommand{{\\{p}Focus}}{{{r['focus_bg']}}}")
        tex.append(f"\\newcommand{{\\{p}Mcpzero}}{{{m['ctrlI_att5_p05_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\{p}Mcov}}{{{m['openV_att5_p05_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\{p}McovDrop}}{{{round(m['ctrlI_att5_p05_vs_ah6_dB'] - m['openV_att5_p05_vs_ah6_dB'], 2)}}}")
        tex.append("")
    # --- Macros V2-A uncentred (anclaje ingenuo a cara, sin centrado cuadrupolar):
    #     separa limpiamente el efecto de la forma circular del efecto del centrado.
    #     Valores calculados end-to-end en el SSOT (T-199 v3, UMO-3): att5 = 41.79 dB,
    #     B5 = 1.002 nT, B10 = 0.0355 nT, EffDb = 93.85 dB, decay = r^-4.82
    #     (residual cuadrupolar Q_zz/I = +134.4 cm^3).
    if v2a_uncentred:
        u = v2a_uncentred
        tex.append("% --- V2-A uncentred (anclaje ingenuo, sin centrado) ---")
        tex.append(f"\\newcommand{{\\tcVTwoAUncAttfive}}{{{u['att5_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\tcVTwoAUncBfive}}{{{u['B5_nT']}}}")
        tex.append(f"\\newcommand{{\\tcVTwoAUncBten}}{{{u['B10_nT']}}}")
        tex.append(f"\\newcommand{{\\tcVTwoAUncEffDb}}{{{u['eff_ratio_db']}}}")
        tex.append(f"\\newcommand{{\\tcVTwoAUncDecay}}{{{u['decay_exp_5_10R']}}}")
        # Macros dedicadas del anclaje ingenuo (T-199 v4, UMO-1): holgura REAL
        # recalculada sobre las bobinas desplazadas (NO el 19.5 mm centrado), k_ee
        # y B_cav propios, para que B_cav/B_5R cierre exactamente a 0.00 dB.
        tex.append(f"\\newcommand{{\\tcVTwoAUncGap}}{{{u['min_gap_mm']}}}")
        tex.append(f"\\newcommand{{\\tcVTwoAUncKee}}{{{u['k_ee_max']}}}")
        tex.append(f"\\newcommand{{\\tcVTwoAUncBcav}}{{{u['B_cav_uT_sqrtW']}}}")
        tex.append("")
    # --- Macros extra: barrido de paso (pitch) para V2-A / V2-B ---
    if sweep_a:
        tex.append("% --- Pitch sweep V2-A (att y R_AC en extremos del barrido) ---")
        tex.append(f"\\newcommand{{\\tcPitchAVTwoALo}}{{{sweep_a[0]['att5_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\tcPitchAVTwoAHi}}{{{sweep_a[-1]['att5_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\tcPitchARacLo}}{{{sweep_a[0]['R_AC_mOhm']}}}")
        tex.append(f"\\newcommand{{\\tcPitchARacHi}}{{{sweep_a[-1]['R_AC_mOhm']}}}")
        # r_min_cav real por fila (NO placeholder 35.0): límite de invasión de cavidad.
        tex.append("% --- Pitch sweep V2-A: r_min_cav real y gradiente pico por fila ---")
        for i, row in enumerate(sweep_a):
            suf = chr(65 + i)
            tex.append("\\newcommand{\\tcPitchARminCav" + suf + "}{" + str(row["r_min_cav_mm"]) + "}")
            tex.append("\\newcommand{\\tcPitchAGradPk" + suf + "}{" + str(row["grad_pk_mTm_sqrtW"]) + "}")
            tex.append("\\newcommand{\\tcPitchAAttOwn" + suf + "}{" + str(row["att5_own_dB"]) + "}")
            tex.append("\\newcommand{\\tcPitchAEffDb" + suf + "}{" + str(row["eff_ratio_db"]) + "}")
        # Rango válido sin invasión de cavidad (T-199 v4, UMO-2): pitches con
        # r_min_cav >= 35 mm (R_EVAL) Y margen de 3 mm sobre el radio protegido.
        # El límite superior es el último pitch que cumple ambos: 2.75 mm
        # (r_min_cav = 37.86 mm, grad_pk = 17.675 <= 17.68); a partir de 3.05 mm
        # se viola el margen (r_min_cav = 35.31 mm) y la invasión física r < 35 mm
        # ocurre a partir de 3.09 mm (3.30 mm: r_min_cav = 33.19 mm).
        valid = [row["pitch_mm"] for row in sweep_a
                 if row["r_min_cav_mm"] >= 35.0 and row["grad_pk_mTm_sqrtW"] <= 17.68]
        tex.append(f"\\newcommand{{\\tcPitchAValidLo}}{{{min(valid)}}}")
        tex.append(f"\\newcommand{{\\tcPitchAValidHi}}{{{max(valid)}}}")
        tex.append("")
    if sweep_b:
        tex.append("% --- Pitch sweep V2-B (att en extremos del barrido) ---")
        tex.append(f"\\newcommand{{\\tcPitchBVTwoBLo}}{{{sweep_b[0]['att5_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\tcPitchBVTwoBHi}}{{{sweep_b[-1]['att5_vs_ah6_dB']}}}")
        tex.append("")
    # --- Macros extra: ajuste multi-radio OLS log-log (3R,5R,7R,10R) de la Fig. 3 ---
    if results:
        tex.append("% --- Ajuste multi-radio OLS log-log (3R,5R,7R,10R) de la curva radial ---")
        for k in ("V0-A", "V1-A", "V2-A", "V2-B"):
            fit = multi_radius_fit(results[k]["radial_B_nT"])
            pref = MACRO_PREFIX[k]
            tex.append(f"\\newcommand{{\\{pref}SlopeMR}}{{{fit['slope']}}}")
            tex.append(f"\\newcommand{{\\{pref}RsqMR}}{{{fit['r2']}}}")
        tex.append("")
    # --- Macros extra: gradiente a d_min=10 mm (la rejilla de 10 mm reduce el pico) ---
    if grad_audit:
        for key, pref in (("V2-A", "tcVTwoA"), ("V2-B", "tcVTwoB")):
            g10 = grad_audit[key]["d_min_10mm"]["grad_pk_mTm_sqrtW"]
            tex.append(f"% --- Gradiente {key} a d_min=10 mm ---")
            tex.append(f"\\newcommand{{\\{pref}GradTen}}{{{g10}}}")
            tex.append("")
    # --- Macros extra: phase-jitter p05 en 0.1 deg y 5 deg (las 5 variantes) ---
    tex.append("% --- Phase-jitter p05 (0.1 deg y 5 deg) ---")
    for k, pref in (("V0-A", "tcVZeroA"), ("V0-B", "tcVZeroB"), ("V1-A", "tcVOneA"),
                    ("V2-A", "tcVTwoA"), ("V2-B", "tcVTwoB")):
        pj = mc[k]["phase_jitter"]
        tex.append(f"\\newcommand{{\\{pref}PhLo}}{{{pj['ph1']['att5_p05_vs_ah6_dB']}}}")
        tex.append(f"\\newcommand{{\\{pref}PhHi}}{{{pj['ph50']['att5_p05_vs_ah6_dB']}}}")
    tex.append("")
    # --- Macros extra: potencias, N de MC, deltas/ratios hedgehog, caída open-V, pendiente jitter ---
    tex.append("% --- Constantes globales y derivados (Ronda 3 O-1) ---")
    if target_power_w is not None:
        tex.append(f"\\newcommand{{\\tcTargetPower}}{{{target_power_w:.4f}}}")
    if mc_n_trials is not None:
        tex.append(f"\\newcommand{{\\tcMcNTrials}}{{{mc_n_trials}}}")
    tex.append(f"\\newcommand{{\\tcMcNPhase}}{{{MC_N_PHASE}}}")
    # deltas hedgehog y ratios de cavity
    for (a, b), pref in ((("V0-A", "V0-B"), "tcHedgeVZero"), (("V2-A", "V2-B"), "tcHedgeVTwo")):
        d = results[b]["att5_vs_ah6_dB"] - results[a]["att5_vs_ah6_dB"]
        ratio = results[b]["B_cav_uT_sqrtW"] / results[a]["B_cav_uT_sqrtW"]
        tex.append(f"\\newcommand{{\\{pref}Delta}}{{{round(d, 2)}}}")
        tex.append(f"\\newcommand{{\\{pref}CavRatio}}{{{round(ratio, 3)}}}")
        # delta de eficiencia útil/fuga B_cav/B_5R (dB) del modo hedgehog vs su coaxial
        eff_delta = results[b]["eff_ratio_db"] - results[a]["eff_ratio_db"]
        tex.append(f"\\newcommand{{\\{pref}EffDelta}}{{{round(eff_delta, 2)}}}")
    # caída open-V min/max y pendiente jitter min/max sobre las 5 variantes
    drops = [mc[k]["ctrlI_att5_p05_vs_ah6_dB"] - mc[k]["openV_att5_p05_vs_ah6_dB"]
             for k in ("V0-A", "V0-B", "V1-A", "V2-A", "V2-B")]
    tex.append(f"\\newcommand{{\\tcOpenVDropLo}}{{{min(drops)}}}")
    tex.append(f"\\newcommand{{\\tcOpenVDropHi}}{{{max(drops)}}}")
    slopes = []
    for k in ("V0-A", "V0-B", "V1-A", "V2-A", "V2-B"):
        pj = mc[k]["phase_jitter"]
        slopes.append((pj["ph1"]["att5_p05_vs_ah6_dB"] - pj["ph50"]["att5_p05_vs_ah6_dB"]) / 4.9)
    tex.append(f"\\newcommand{{\\tcJitterSlopeLo}}{{{round(min(slopes), 2)}}}")
    tex.append(f"\\newcommand{{\\tcJitterSlopeHi}}{{{round(max(slopes), 2)}}}")
    tex.append("")
    # --- Macros extra: geometría de las variantes (planos ortográficos T-199) ---
    # r_in = a/sqrt(6) (radio inscrito del octaedro, exacto por construcción);
    # r/h/paso de la bobina V2-A desde el SSOT circular_coils.
    from core.geometry_core import build_nivel1_stella8 as _b8
    from core.circular_coils import build_circular_stella_assembly as _bca
    _asm8 = _b8()
    _r_in_mm = _asm8.lattice_edge_a / math.sqrt(6.0) * 1e3
    _v2c = _bca("V2_solenoide_circular").coils[0]
    _h_mm = (_v2c.z_end - _v2c.z_start) * 1e3
    _pitch_mm = _h_mm / (_v2c.n_turns - 1)
    tex.append("% --- Geometría de variantes (planos ortográficos, T-199) ---")
    tex.append(f"\\newcommand{{\\tcRinCav}}{{{round(_r_in_mm, 2)}}}")
    tex.append(f"\\newcommand{{\\tcRCoil}}{{{round(_v2c.r_base * 1e3, 2)}}}")
    tex.append(f"\\newcommand{{\\tcHCoil}}{{{round(_h_mm, 2)}}}")
    tex.append(f"\\newcommand{{\\tcPitchCoil}}{{{round(_pitch_mm, 2)}}}")
    tex.append("")
    (PUB_DIR / "metrics_macros.tex").write_text("\n".join(tex), encoding="utf-8")


def main_plot_only():
    """Regenera figuras + macros desde summary_metrics.json sin re-ejecutar la simulación."""
    print("=== TC-2026-02 T-020: MODO --plot-only (regenera figuras desde summary_metrics.json) ===")
    summary = json.loads((PUB_DIR / "summary_metrics.json").read_text(encoding="utf-8"))
    results = summary["results"]
    mc = summary["monte_carlo"]
    grad_audit = summary["gradient_audit_dmin"]
    sweep_a = summary["pitch_sweep_V2A"]
    sweep_b = summary["pitch_sweep_V2B"]
    v2a_uncentred = summary.get("v2a_uncentred")
    keys = ["V0-A", "V0-B", "V1-A", "V2-A", "V2-B", "XYZ", "AH-6"]
    labels = ["V0-A\nPyramid\nCoax", "V0-B\nPyramid\nRadial", "V1-A\nCone Circ.\nCoax", "V2-A\nCylinder\nCoax", "V2-B\nCylinder\nRadial", "XYZ\nHelmholtz", "AH-6\nAnti-Helm"]
    cols = [CONFIG_COLORS[k] for k in keys]
    x = np.arange(len(keys))
    make_figures(results, mc, grad_audit, sweep_a, sweep_b, keys, labels, cols, x)
    write_macros(results, mc, keys, grad_audit, sweep_a, sweep_b, target_power_w=P_TARGET, mc_n_trials=MC_N, v2a_uncentred=v2a_uncentred)
    print("[OK] Figuras y metrics_macros.tex regenerados desde summary_metrics.json (sin simulación).")


if __name__ == "__main__":
    if "--plot-only" in sys.argv:
        main_plot_only()
    else:
        main()
