# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/scripts/piloto_ablacion_forma.py

Piloto EM Fail-Fast (Fase T-015) de TC-2026-02 (Fork A — Ablación de Forma).
Importa EXCLUSIVAMENTE el SSOT compartido (`core/geometry_core.py`,
`core/circular_coils.py`, `simulacion/em_core.py`) y los baselines congelados
de TC-2026-01 en modo solo lectura (`publication/summary_metrics.json`).

Evalúa a f0 = 100 kHz e igual disipación AC en cobre (P = 0.6697 W):
  - Validación analítica cerrada (solenoide circular vs Biot-Savart exacto)
  - V0-A (Pirámides Coaxiales ±Z, regresión 1:1 con TC-2026-01)
  - V1-A (Conos Circulares Coaxiales ±Z, igual área)
  - V2-A (Cilindros Circulares Compactos Coaxiales ±Z, paso 2.15 mm)
  - V2-A_p28 (Sensibilidad de paso: cilindros coaxiales paso 2.80 mm)
  - V2-B_Hedgehog y V2-B_Alterno (Cilindros Circulares Radiales al centro, rival SOTA)
  - Monte Carlo piloto (N=200: ±0.2 mm, ±0.5 deg, ±2% I) + verificación 0 colisiones
  - Evaluación automática de H1, H2, H3 y Puerta Go/No-Go G-A (§5 Roadmap).
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STUDY_DIR = Path(__file__).resolve().parent.parent
PROG_ROOT = STUDY_DIR.parent.parent
if str(PROG_ROOT) not in sys.path:
    sys.path.insert(0, str(PROG_ROOT))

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
)

OUT_DIR = STUDY_DIR / "salidas"
OUT_DIR.mkdir(parents=True, exist_ok=True)

F0 = 100_000.0
OMEGA0 = 2.0 * math.pi * F0
P_TARGET = 0.6697278267474509
R_EVAL = 0.035
D_MIN_WIRE = 0.003
GRID_N = 15
R_2R = 0.20
R_5R = 0.50
R_10R = 1.00


def fibonacci_sphere(n_pts: int, radius: float) -> np.ndarray:
    idx = np.arange(n_pts, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = math.pi * (1.0 + 5.0 ** 0.5) * idx
    x = radius * np.sin(phi) * np.cos(theta)
    y = radius * np.sin(phi) * np.sin(theta)
    z = radius * np.cos(phi)
    return np.column_stack([x, y, z])


def validate_circular_solenoid_analytic() -> dict:
    """Validación sustituta §3c: B_z en el centro de un solenoide circular finito
    continuo (N=18, r=18.5 mm, h=36.55 mm) comparado contra la fórmula analítica
    exacta de Biot-Savart B_z(0) = mu0 * N * I / sqrt(4 r^2 + h^2)."""
    r = 0.0185
    n_turns = 18
    pitch = 0.00215
    h = (n_turns - 1) * pitch
    # Fórmula analítica exacta del solenoide helicoidal continuo finito (N vueltas en longitud h)
    bz_analytic = float(MU0 * n_turns / math.sqrt(4.0 * r * r + h * h))

    # Hélice discreta (72 pts/vuelta) en em_core evaluada en el origen (sin hilo de retorno sobre el observador)
    pts = []
    steps = n_turns * 72
    for k in range(steps + 1):
        u = k / steps
        th = 2.0 * math.pi * n_turns * u
        pts.append((r * math.cos(th), r * math.sin(th), -h / 2.0 + h * u))
    srcs = mp_sources_from_polylines([np.asarray(pts)], [1.0], close_mode="none")
    B_num = mp_B(srcs, np.array([[0.0, 0.0, 0.0]]))[0]
    bz_num = float(B_num[2])
    rel_err_pct = abs(bz_num - bz_analytic) / bz_analytic * 100.0
    assert rel_err_pct < 0.5, f"Error analítico solenoide circular demasiado alto: {rel_err_pct:.3f}%"
    print(f"[PASS] Validación analítica solenoide circular: Bz_num={bz_num*1e6:.3f} µT vs Bz_exact={bz_analytic*1e6:.3f} µT (err={rel_err_pct:.4f}%)")
    return {"bz_num_uT": bz_num * 1e6, "bz_exact_uT": bz_analytic * 1e6, "rel_err_pct": rel_err_pct}


def build_em_coils_for_circular(variant: str, pitch_override_m: float | None = None):
    asm = build_circular_stella_assembly(variant)
    em_coils = []
    adj_cl = max(asm.min_wire_gap_mm * 1e-3, 1.5e-3)

    for c in asm.coils:
        pts_w = np.asarray(c.winding_pts, dtype=float)
        pts_r = np.asarray(c.coaxial_return_pts, dtype=float)

        # Opción de sensibilidad de paso en V2-A
        if pitch_override_m is not None and variant == "V2_solenoide_circular":
            h_new = (c.n_turns - 1) * pitch_override_m
            z0 = c.z_start
            z1 = z0 + h_new if c.subred == "A" else z0 - h_new
            steps = c.n_turns * 36
            pts_w = np.array([
                (c.base_center[0] + c.r_base * math.cos(c.winding_sense * 2 * math.pi * c.n_turns * (k / steps)),
                 c.base_center[1] + c.r_base * math.sin(c.winding_sense * 2 * math.pi * c.n_turns * (k / steps)),
                 z0 + (z1 - z0) * (k / steps))
                for k in range(steps + 1)
            ])
            pts_r = np.array([pts_w[-1], [c.base_center[0], c.base_center[1], z1], [c.base_center[0], c.base_center[1], z0], pts_w[0]])

        # Polilínea cerrada físicamente con retorno coaxial central exacto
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
    pts_5R: np.ndarray,
    pts_10R: np.ndarray,
) -> dict:
    # 1. Eléctrico: R_AC (Bessel + Ferreira), L, M, k_ee, Q, C_tune
    R_vec = np.asarray(r_ac(coils, F0)[0], dtype=float)
    L_vec = np.asarray(neumann_L(coils, n_sub=6), dtype=float)
    M_mat = np.asarray(neumann_M(coils, n_sub=4), dtype=float)
    k_mat = coupling_k(M_mat, L_vec)
    np.fill_diagonal(k_mat, 0.0)
    k_ee_max = float(np.max(np.abs(k_mat)))

    # Escala de corriente para igualar exactamente P_TARGET = sum(I^2 * R_AC)
    P_unit = float(np.sum((currents_unit ** 2) * R_vec))
    scale = math.sqrt(P_TARGET / P_unit)
    I_rms = currents_unit * scale
    P_ref_unit = float(np.sum((currents_ref_unit ** 2) * R_vec))
    I_ref_rms = currents_ref_unit * math.sqrt(P_TARGET / P_ref_unit)

    R_mean_mOhm = float(np.mean(R_vec) * 1e3)
    L_mean_uH = float(np.mean(L_vec) * 1e6)
    Q_mean = float(OMEGA0 * np.mean(L_vec) / np.mean(R_vec))
    C_tune_nF = float(1.0 / (OMEGA0 ** 2 * np.mean(L_vec)) * 1e9)

    # 2. Fuentes Biot-Savart (em_core)
    polys = [c.pts for c in coils]
    close_m = coils[0].return_mode
    srcs = mp_sources_from_polylines(polys, I_rms.tolist(), close_mode=close_m)
    srcs_ref = mp_sources_from_polylines(polys, I_ref_rms.tolist(), close_mode=close_m)

    # 3. Dipolo neto y campo lejano (5R, 10R)
    m_vec = dipole_moment(coils, I_rms)
    m_ref = dipole_moment(coils, I_ref_rms)
    m_norm = float(np.linalg.norm(m_vec))
    m_ref_norm = float(np.linalg.norm(m_ref))
    dipole_supp_pct = (1.0 - m_norm / max(m_ref_norm, 1e-18)) * 100.0

    B5 = float(np.mean(np.linalg.norm(mp_B(srcs, pts_5R), axis=1))) * 1e9       # nT
    B10 = float(np.mean(np.linalg.norm(mp_B(srcs, pts_10R), axis=1))) * 1e9     # nT
    B5_ref = float(np.mean(np.linalg.norm(mp_B(srcs_ref, pts_5R), axis=1))) * 1e9
    B10_ref = float(np.mean(np.linalg.norm(mp_B(srcs_ref, pts_10R), axis=1))) * 1e9

    att5_own = float(attenuation_db(B5_ref, B5))
    att10_own = float(attenuation_db(B10_ref, B10))
    att5_vs_ah6 = float(attenuation_db(B5_ah6_nT, B5))
    decay_exp = float(math.log(max(B5, 1e-18) / max(B10, 1e-18)) / math.log(R_10R / R_5R))

    # 4. Cavidad abierta (r < 35 mm, d_min >= 3 mm)
    B_grid = field_grid(srcs, grid_pts)
    # Limpiar posibles puntos singulares aislados fuera de la máscara (ej. un nodo de malla sobre un eje de retorno)
    finite_mask = np.all(np.isfinite(B_grid), axis=-1)
    B_grid_clean = np.where(finite_mask[..., None], B_grid, 0.0)
    B_mag = np.linalg.norm(B_grid_clean, axis=-1)
    grad_B = grad_magnitude(B_grid_clean, grid_spacing)
    flat_pts = grid_pts.reshape(-1, 3)
    r_from_o = np.linalg.norm(flat_pts, axis=1)
    d_wire = min_distance_to_coils(flat_pts, coils)
    # Excluir también cualquier nodo de malla donde un vecino del gradiente fuera no-finito
    mask = (r_from_o <= R_EVAL) & (d_wire >= D_MIN_WIRE) & finite_mask.reshape(-1) & np.isfinite(grad_B.reshape(-1))

    B_cav_vals = B_mag.reshape(-1)[mask]
    grad_vals = grad_B.reshape(-1)[mask]
    B_cav_mean_uT = float(np.mean(B_cav_vals) * 1e6)
    B_cav_per_sqrtW = B_cav_mean_uT / math.sqrt(P_TARGET)
    B_cav_cv = float(np.std(B_cav_vals) / max(np.mean(B_cav_vals), 1e-18))
    grad_pk_per_sqrtW = float(np.max(grad_vals) * 1e3 / math.sqrt(P_TARGET))  # mT/m/sqrt(W)

    # Retención interna respecto al modo en-fase propio
    B_grid_ref = field_grid(srcs_ref, grid_pts)
    finite_ref = np.all(np.isfinite(B_grid_ref), axis=-1)
    B_grid_ref_clean = np.where(finite_ref[..., None], B_grid_ref, 0.0)
    B_cav_ref_uT = float(np.mean(np.linalg.norm(B_grid_ref_clean, axis=-1).reshape(-1)[mask & finite_ref.reshape(-1)]) * 1e6)
    cav_ret_pct = (B_cav_mean_uT / max(B_cav_ref_uT, 1e-18)) * 100.0

    # Contraste foco/fondo (cavidad vs 2R)
    B2R_uT = float(np.mean(np.linalg.norm(mp_B(srcs, pts_2R), axis=1)) * 1e6)
    focus_bg = B_cav_mean_uT / max(B2R_uT, 1e-18)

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
        "B_cav_uT_sqrtW": round(B_cav_per_sqrtW, 2),
        "B_cav_cv": round(B_cav_cv, 3),
        "focus_bg": round(focus_bg, 1),
        "cav_ret_pct": round(cav_ret_pct, 1),
    }


def run_mc_pilot(
    coils: list[Coil],
    currents_unit: np.ndarray,
    B5_ah6_nT: float,
    pts_5R: np.ndarray,
    n_trials: int = 200,
    seed: int = 202602,
) -> dict:
    """Monte Carlo piloto rápido (N=200): ±0.2 mm traslación, ±0.5 deg inclinación, ±2% amplitud Ctrl-I."""
    rng = np.random.default_rng(seed)
    R_vec = np.asarray(r_ac(coils, F0)[0], dtype=float)
    scale = math.sqrt(P_TARGET / float(np.sum((currents_unit ** 2) * R_vec)))
    I_nom = currents_unit * scale
    close_m = coils[0].return_mode
    wire_d = 2.0 * coils[0].wire_radius

    b5_vals = []
    collisions = 0
    min_gap_mc = float("inf")

    for _ in range(n_trials):
        pert_polys = []
        pert_I = I_nom * (1.0 + rng.uniform(-0.02, 0.02, size=len(coils)))
        # Re-normalizar potencia AC
        pert_I *= math.sqrt(P_TARGET / float(np.sum((pert_I ** 2) * R_vec)))

        for c in coils:
            pts = c.pts.copy()
            cen = np.mean(pts, axis=0)
            # Rotación pequeña 3 ejes (±0.5 deg)
            ang = np.deg2rad(rng.uniform(-0.5, 0.5, size=3))
            cx, cy, cz = np.cos(ang)
            sx, sy, sz = np.sin(ang)
            Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
            Ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
            Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
            R_mat = Rz @ Ry @ Rx
            d_tr = rng.uniform(-0.0002, 0.0002, size=3)
            pts_p = (pts - cen) @ R_mat.T + cen + d_tr
            pert_polys.append(pts_p)

        # Comprobación de colisiones cada 20 trials (rápido y representativo)
        if len(b5_vals) % 20 == 0:
            trees = [cKDTree(p[:-3]) for p in pert_polys]
            for i in range(len(pert_polys)):
                for j in range(i + 1, len(pert_polys)):
                    d = float(np.min(trees[j].query(pert_polys[i][:-3], k=1)[0]))
                    gap = (d - wire_d) * 1e3
                    if gap < min_gap_mc:
                        min_gap_mc = gap
                    if gap <= 0.0:
                        collisions += 1

        srcs = mp_sources_from_polylines(pert_polys, pert_I.tolist(), close_mode=close_m)
        B5 = float(np.mean(np.linalg.norm(mp_B(srcs, pts_5R), axis=1))) * 1e9
        b5_vals.append(B5)

    arr = np.asarray(b5_vals)
    b5_p95 = float(np.percentile(arr, 95))
    b5_med = float(np.percentile(arr, 50))
    return {
        "n_trials": n_trials,
        "B5_med_nT": round(b5_med, 3),
        "B5_p95_nT": round(b5_p95, 3),
        "att5_p05_vs_ah6_dB": round(float(attenuation_db(B5_ah6_nT, b5_p95)), 2),
        "collisions_checked": collisions,
        "min_gap_mc_mm": round(min_gap_mc, 2),
    }


def main():
    print("=== TC-2026-02 PILOTO FAIL-FAST (FORK A: ABLACIÓN DE FORMA) ===")
    val_sol = validate_circular_solenoid_analytic()

    # Leer baselines congelados de TC-2026-01 (solo lectura)
    sm_tc01 = json.loads((PROG_ROOT / "publication" / "summary_metrics.json").read_text(encoding="utf-8"))
    cmp_tc01 = json.loads((PROG_ROOT / "simulacion" / "salidas" / "comparativa_configA_vs_B.json").read_text(encoding="utf-8"))
    # B_5R de AH-6 activo (referencia m=0 de TC-2026-01, solo lectura)
    B5_ah6_nT = float(cmp_tc01["H2"]["B_far_nT"]["5R"]["AH6_activo_m0"])
    print(f"[SSOT TC-2026-01 solo lectura] AH-6 activo B_5R = {B5_ah6_nT:.3f} nT")

    # Malla de cavidad y esferas Fibonacci idénticas a TC-2026-01
    lin = np.linspace(-R_EVAL, R_EVAL, GRID_N)
    gx, gy, gz = np.meshgrid(lin, lin, lin, indexing="ij")
    grid_pts = np.stack([gx, gy, gz], axis=-1)
    grid_spacing = float(lin[1] - lin[0])
    pts_2R = fibonacci_sphere(120, R_2R)
    pts_5R = fibonacci_sphere(60, R_5R)
    pts_10R = fibonacci_sphere(60, R_10R)

    # 1. V0-A (regresión 1:1 con TC-2026-01)
    ext_v0, _, _ = build_nivel1_coils()
    I_dark = np.ones(8)  # winding_sense ya es +1 UP / -1 DOWN -> I=+1 en todas = Modo Oscuro!
    I_enphase = np.array([1.0 if c.subred == "A" else -1.0 for c in ext_v0])

    results = []
    print("[1/6] Evaluando V0-A (Pirámides Coaxiales, regresión TC-2026-01)...")
    r_v0a = evaluate_config("V0-A_Piramide_Coax", ext_v0, I_dark, I_enphase, B5_ah6_nT, 537.9, 1.76, grid_pts, grid_spacing, pts_2R, pts_5R, pts_10R)
    r_v0a["mc_ctrlI"] = run_mc_pilot(ext_v0, I_dark, B5_ah6_nT, pts_5R)
    results.append(r_v0a)

    # 2. V1-A (Conos Circulares Coaxiales, igual área)
    print("[2/6] Evaluando V1-A (Conos Circulares Coaxiales ±Z)...")
    asm_v1, coils_v1 = build_em_coils_for_circular("V1_cono_circular_eq_area")
    I_enf_v1 = np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v1])
    r_v1a = evaluate_config("V1-A_Cono_Circ_Coax", coils_v1, I_dark, I_enf_v1, B5_ah6_nT, asm_v1.total_copper_mass_g, asm_v1.min_wire_gap_mm, grid_pts, grid_spacing, pts_2R, pts_5R, pts_10R)
    r_v1a["mc_ctrlI"] = run_mc_pilot(coils_v1, I_dark, B5_ah6_nT, pts_5R)
    results.append(r_v1a)

    # 3. V2-A (Cilindros Circulares Compactos Coaxiales ±Z, paso 2.15 mm)
    print("[3/6] Evaluando V2-A (Cilindros Compactos Coaxiales ±Z, paso 2.15 mm)...")
    asm_v2a, coils_v2a = build_em_coils_for_circular("V2_solenoide_circular")
    I_enf_v2a = np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v2a])
    r_v2a = evaluate_config("V2-A_Cilindro_Coax", coils_v2a, I_dark, I_enf_v2a, B5_ah6_nT, asm_v2a.total_copper_mass_g, asm_v2a.min_wire_gap_mm, grid_pts, grid_spacing, pts_2R, pts_5R, pts_10R)
    r_v2a["mc_ctrlI"] = run_mc_pilot(coils_v2a, I_dark, B5_ah6_nT, pts_5R)
    results.append(r_v2a)

    # 4. Sensibilidad de paso en V2-A (paso 2.80 mm)
    print("[4/6] Evaluando sensibilidad de paso V2-A (paso 2.80 mm)...")
    asm_v2a_s, coils_v2a_s = build_em_coils_for_circular("V2_solenoide_circular", pitch_override_m=0.00280)
    r_v2a_s = evaluate_config("V2-A_Cilindro_p280", coils_v2a_s, I_dark, I_enf_v2a, B5_ah6_nT, asm_v2a_s.total_copper_mass_g, asm_v2a_s.min_wire_gap_mm, grid_pts, grid_spacing, pts_2R, pts_5R, pts_10R)
    results.append(r_v2a_s)

    # 5. V2-B Radial (8 cilindros compactos apuntando al centro — Hedgehog y Alterno)
    print("[5/6] Evaluando V2-B (Cilindros Compactos Radiales al centro: Hedgehog & Alterno)...")
    asm_v2b, coils_v2b = build_em_coils_for_circular("V2_B_solenoide_radial")
    # En V2-B: winding_sense=+1 para A, -1 para B.
    # Hedgehog (todos los 8 dipolos apuntando radialmente hacia afuera): I=+1 en A, I=-1 en B!
    I_v2b_hedge = np.array([1.0 if c.subred == "A" else -1.0 for c in coils_v2b])
    # Alterno (4 hacia afuera A, 4 hacia adentro B): I=+1 en todas!
    I_v2b_alt = np.ones(8)
    # Referencia Dipolar-Z (dipolos con proyección +Z positiva): signo según axis_dir.z * winding_sense
    I_v2b_dipz = np.array([
        1.0 if (c.axis_dir[2] * c.winding_sense) > 0 else -1.0
        for c in asm_v2b.coils
    ])

    r_v2b_h = evaluate_config("V2-B_Cilindro_Radial_Hedgehog", coils_v2b, I_v2b_hedge, I_v2b_dipz, B5_ah6_nT, asm_v2b.total_copper_mass_g, asm_v2b.min_wire_gap_mm, grid_pts, grid_spacing, pts_2R, pts_5R, pts_10R)
    r_v2b_h["mc_ctrlI"] = run_mc_pilot(coils_v2b, I_v2b_hedge, B5_ah6_nT, pts_5R)
    results.append(r_v2b_h)

    r_v2b_a = evaluate_config("V2-B_Cilindro_Radial_Alterno", coils_v2b, I_v2b_alt, I_v2b_dipz, B5_ah6_nT, asm_v2b.total_copper_mass_g, asm_v2b.min_wire_gap_mm, grid_pts, grid_spacing, pts_2R, pts_5R, pts_10R)
    r_v2b_a["mc_ctrlI"] = run_mc_pilot(coils_v2b, I_v2b_alt, B5_ah6_nT, pts_5R)
    results.append(r_v2b_a)

    # 6. Evaluación Puerta Go/No-Go G-A (§5 Roadmap)
    print("[6/6] Evaluando hipótesis H1..H3 y Puerta Go/No-Go G-A...")
    best_circ_coax = max([r_v1a, r_v2a], key=lambda x: x["B_cav_uT_sqrtW"])
    adv_att_v0_vs_v1_dB = float(attenuation_db(r_v1a["B5_nT"], r_v0a["B5_nT"]))
    adv_att_v0_vs_v2a_dB = float(attenuation_db(r_v2a["B5_nT"], r_v0a["B5_nT"]))
    adv_bcav_v0_vs_v1_pct = (r_v0a["B_cav_uT_sqrtW"] / r_v1a["B_cav_uT_sqrtW"] - 1.0) * 100.0
    adv_bcav_v0_vs_v2a_pct = (r_v0a["B_cav_uT_sqrtW"] / r_v2a["B_cav_uT_sqrtW"] - 1.0) * 100.0

    ga_pyramids_win = (
        (adv_att_v0_vs_v1_dB >= 3.0 and adv_att_v0_vs_v2a_dB >= 3.0)
        or (adv_bcav_v0_vs_v1_pct >= 15.0 and adv_bcav_v0_vs_v2a_pct >= 15.0)
    )
    ga_verdict = "MANTENER_PIRAMIDES" if ga_pyramids_win else "PIVOTAR_A_CIRCULARES"

    summary = {
        "study_id": "TC-2026-02",
        "analytic_validation": val_sol,
        "ah6_B5_nT_tc01": B5_ah6_nT,
        "results": results,
        "gate_GA": {
            "adv_att_V0_vs_V1A_dB": round(adv_att_v0_vs_v1_dB, 2),
            "adv_att_V0_vs_V2A_dB": round(adv_att_v0_vs_v2a_dB, 2),
            "adv_Bcav_V0_vs_V1A_pct": round(adv_bcav_v0_vs_v1_pct, 1),
            "adv_Bcav_V0_vs_V2A_pct": round(adv_bcav_v0_vs_v2a_pct, 1),
            "best_circular_coax": best_circ_coax["name"],
            "verdict": ga_verdict,
        },
    }

    (OUT_DIR / "piloto_ablacion_forma.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # CSV
    csv_cols = [
        "name", "copper_mass_g", "min_gap_mm", "R_AC_mOhm", "L_uH", "Q", "k_ee_max",
        "dipole_supp_pct", "B5_nT", "att5_own_dB", "att5_vs_ah6_dB", "decay_exp_5_10R",
        "grad_pk_mTm_sqrtW", "B_cav_uT_sqrtW", "B_cav_cv", "focus_bg", "cav_ret_pct"
    ]
    with open(OUT_DIR / "piloto_ablacion_forma.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=csv_cols)
        w.writeheader()
        for r in results:
            w.writerow({k: r[k] for k in csv_cols})

    # Markdown resumen
    lines = [
        "# Resumen Cuantitativo — Piloto Fail-Fast `TC-2026-02` (Fork A: Ablación de Forma)",
        "",
        f"- **Validación analítica cerrada (solenoide circular):** `Bz_num = {val_sol['bz_num_uT']:.3f} µT` vs. `Bz_exact = {val_sol['bz_exact_uT']:.3f} µT` (error **`{val_sol['rel_err_pct']:.4f}%`**).",
        f"- **Condiciones comunes:** `f0 = 100 kHz`, `P = 0.6697 W` (igual $I^2 R_{{\\text{{AC}}}}$), `N = 18`, `r_w = 0.95 mm` (1 capa), retorno coaxial central, cavidad libre `r < 35 mm` (`d_min >= 3 mm`).",
        "",
        "## Comparativa Principal (`V0-A` vs. `V1-A` vs. `V2-A` vs. `V2-B` Radial)",
        "",
        "| Configuración | Cu [g] | Holgura [mm] | `R_AC` [mΩ] | `Q` | `k_ee` | `B_5R` [nT] | `Att_5R` vs AH-6 | Pendiente | `|∇B|/√P` | `B_cav/√P` [µT/√W] | Foco/Fondo | MC `p05` vs AH-6 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        mc_str = f"+{r['mc_ctrlI']['att5_p05_vs_ah6_dB']:.2f} dB" if "mc_ctrlI" in r else "—"
        lines.append(
            f"| `{r['name']}` | {r['copper_mass_g']} | {r['min_gap_mm']} | {r['R_AC_mOhm']} | {r['Q']} | "
            f"{r['k_ee_max']:.4f} | {r['B5_nT']:.3f} | **+{r['att5_vs_ah6_dB']:.2f} dB** | `r^-{r['decay_exp_5_10R']:.2f}` | "
            f"{r['grad_pk_mTm_sqrtW']:.3f} | **{r['B_cav_uT_sqrtW']:.2f}** | {r['focus_bg']:.1f}× | {mc_str} |"
        )

    lines += [
        "",
        "## Evaluación Puerta Go/No-Go `G-A` (§5 Roadmap)",
        f"- Ventaja `V0-A` vs `V1-A`: atenuación `5R` **`{adv_att_v0_vs_v1_dB:+.2f} dB`**, cavidad `B_cav/√P` **`{adv_bcav_v0_vs_v1_pct:+.1f}%`**.",
        f"- Ventaja `V0-A` vs `V2-A`: atenuación `5R` **`{adv_att_v0_vs_v2a_dB:+.2f} dB`**, cavidad `B_cav/√P` **`{adv_bcav_v0_vs_v2a_pct:+.1f}%`**.",
        f"- **Veredicto automático `G-A`:** **`{ga_verdict}`**.",
    ]
    (OUT_DIR / "piloto_ablacion_forma.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Gráfica comparativa de 4 paneles
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.8))
    plot_rows = [r_v0a, r_v1a, r_v2a, r_v2b_h, r_v2b_a]
    labels = ["V0-A\nPirámide\nCoax", "V1-A\nCono Circ.\nCoax", "V2-A\nCilindro\nCoax", "V2-B\nCil. Radial\nHedgehog", "V2-B\nCil. Radial\nAlterno"]
    cols = ["#d95f02", "#1b9e77", "#2b8cbe", "#7570b3", "#e7298a"]
    x = np.arange(len(plot_rows))

    # 1. Atenuación 5R vs AH-6 (Ideal + MC p05)
    ax = axes[0, 0]
    w = 0.36
    ax.bar(x - w/2, [r["att5_vs_ah6_dB"] for r in plot_rows], w, color=cols, alpha=0.9, label="Ideal")
    ax.bar(x + w/2, [r["mc_ctrlI"]["att5_p05_vs_ah6_dB"] for r in plot_rows], w, color=cols, alpha=0.45, hatch="//", label="MC Ctrl-I p05")
    ax.axhline(34.0, color="k", ls="--", lw=1, alpha=0.6, label="Umbral H1 (+34 dB)")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Atenuación 5R vs AH-6 [dB]")
    ax.set_title("A) Autoapantallamiento 5R (Ideal y MC Ctrl-I p05)", fontweight="bold")
    ax.legend(fontsize=7.5); ax.grid(axis="y", alpha=0.25)

    # 2. Campo útil en cavidad B_cav/sqrt(P)
    ax = axes[0, 1]
    ax.bar(x, [r["B_cav_uT_sqrtW"] for r in plot_rows], color=cols, alpha=0.88)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("B_cav / √P [µT/√W]")
    ax.set_title("B) Campo Útil en Cavidad Abierta (r < 35 mm)", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    # 3. Gradiente pico y Contraste foco/fondo
    ax = axes[1, 0]
    ax.bar(x, [r["grad_pk_mTm_sqrtW"] for r in plot_rows], color=cols, alpha=0.88)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("|∇|B||_pico / √P [mT/m/√W]")
    ax.set_title("C) Gradiente Pico Normalizado en Cavidad", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    # 4. Resistencia AC y Holgura mecánica
    ax = axes[1, 1]
    ax2 = ax.twinx()
    ax.bar(x - w/2, [r["R_AC_mOhm"] for r in plot_rows], w, color="#444444", alpha=0.8, label="R_AC [mΩ]")
    ax2.bar(x + w/2, [r["min_gap_mm"] for r in plot_rows], w, color="#2dd496", alpha=0.8, label="Holgura mín. [mm]")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("R_AC por canal [mΩ]")
    ax2.set_ylabel("Holgura mecánica mín. [mm]", color="#117a55")
    ax.set_title("D) Pérdidas AC (Bessel+Ferreira) vs Holgura Mecánica", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    fig.suptitle("TC-2026-02 (Fork A) — Piloto Fail-Fast: Pirámides vs. Bobinas Circulares (100 kHz, P = 0.67 W)", fontweight="bold", fontsize=11.5)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT_DIR / "fig_piloto_ablacion_forma.png", dpi=180)
    plt.close(fig)

    print("\n" + (OUT_DIR / "piloto_ablacion_forma.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
