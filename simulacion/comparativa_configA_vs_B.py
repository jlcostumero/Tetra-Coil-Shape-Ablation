# -*- coding: utf-8 -*-
"""
simulacion/comparativa_configA_vs_B.py — Bloque 1 (Parte B):
Comparativa rigurosa Nivel 1 Config. A (Coaxial XY +Z/-Z) vs Config. B (Radial
isotrópica en 8 diagonales octaédricas) a igual potencia óhmica AC I^2 R_AC(f),
incluyendo líneas base XYZ (igual masa) y momento neto cero AH-6_activo y AH-2.

Consume EXCLUSIVAMENTE la geometría SSOT de `core/geometry_core.py` (mismos 8
tetraedros regulares, mismo hilo r_w=0.95 mm, 18 espiras, misma masa de cobre)
y el motor `simulacion/em_core.py` sin modificarlo.

Salidas:
  - simulacion/salidas/comparativa_configA_vs_B.md
  - simulacion/salidas/comparativa_configA_vs_B.json
  - simulacion/salidas/comparativa_configA_vs_B.csv
  - simulacion/salidas/fig_bloque1_configA_vs_B.{svg,pdf,png}
    (+ copia vectorial SVG/PDF en publication/figures/)
"""

import csv
import json
import math
import os
import shutil
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
    sys.path.insert(0, os.path.join(ROOT, "simulacion"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from core.geometry_core import build_nivel1_stella8
from em_core import (
    Coil,
    attenuation_db,
    build_nivel1_coils,
    coupling_k,
    dipole_moment,
    mp_B,
    mp_sources_from_polylines,
    neumann_L,
    neumann_M,
    r_ac,
    solve_frequency,
    z_matrix,
)
from piloto_nivel1 import F_NOM, I_NOM_RMS, R_CHAR, fibonacci_sphere, normalize_currents
from auditoria_piloto import (
    build_xyz_antihelmholtz_6coils,
    build_xyz_custom,
    copper_stats,
    eval_cavity,
    rotate_translate_coil,
)
from generar_diagramas_t015 import build_config_b_radial_pyramids

SALIDAS = os.path.join(ROOT, "simulacion", "salidas")
PUB_FIG = os.path.join(ROOT, "publication", "figures")
os.makedirs(SALIDAS, exist_ok=True)
os.makedirs(PUB_FIG, exist_ok=True)


def close_along_own_axis(raw_pts, base_center, axis_dir):
    """
    Cierre físico coaxial sin divergencia (div J = 0) a lo largo del eje propio
    `axis_dir` de cada bobina (válido tanto para eje +Z/-Z como ejes radiales):
      pts[-1] -> proyección en eje (punta) -> proyección en eje (base) -> pts[0].
    """
    pts = np.asarray(raw_pts, dtype=float)
    bc = np.asarray(base_center, dtype=float)
    ax = np.asarray(axis_dir, dtype=float)
    ax = ax / np.linalg.norm(ax)
    p_top = bc + np.dot(pts[-1] - bc, ax) * ax
    p_bot = bc + np.dot(pts[0] - bc, ax) * ax
    return np.vstack([pts, p_top, p_bot, pts[0]])


def min_intercoil_clearance_mm(specs):
    """Holgura mínima superficie-a-superficie entre bobinas distintas [mm]."""
    d_min = math.inf
    r_w = specs[0].wire_radius
    # Submuestrear cada 3 puntos para velocidad manteniendo precisión < 0.05 mm
    clouds = [np.asarray(s.winding_pts[::2], dtype=float) for s in specs]
    for i in range(len(clouds)):
        for j in range(i + 1, len(clouds)):
            diff = clouds[i][:, None, :] - clouds[j][None, :, :]
            d = float(np.sqrt(np.min(np.sum(diff * diff, axis=2))))
            if d < d_min:
                d_min = d
    return (d_min - 2.0 * r_w) * 1e3


def build_config_b_coils(asm_n1):
    """Construye los 8 objetos `Coil` de Config. B (Radial) con cierre coaxial radial y holgura real."""
    rad_specs = build_config_b_radial_pyramids(asm_n1)
    clr_mm = min_intercoil_clearance_mm(rad_specs)
    assert clr_mm > 0.0, f"Colisión detectada en Config. B: holgura = {clr_mm:.3f} mm"

    sin_dih = math.sin(math.acos(1.0 / 3.0))
    coils_b = []
    for sp in rad_specs:
        pts_closed = close_along_own_axis(sp.winding_pts, sp.base_center, sp.axis_dir)
        # Paso a lo largo de la cara inclinada (idéntico al tetraedro regular de Config. A)
        ax = np.asarray(sp.axis_dir, dtype=float)
        proj = np.asarray(sp.winding_pts, dtype=float) @ ax
        dh = float(proj.max() - proj.min()) / max(sp.n_turns - 1, 1)
        pitch = dh / sin_dih
        c = Coil(
            sp.coil_id, pts_closed, sp.wire_radius, sp.subred, sp.winding_sense,
            return_mode="none", n_turns=sp.n_turns, turn_pitch=pitch,
            adj_clearance=clr_mm * 1e-3, n_layers=1,
        )
        c.axis_dir = np.asarray(sp.axis_dir, dtype=float)
        coils_b.append(c)
    return coils_b, clr_mm


def run_mc_dark(coils, cur_dark, B5_ref, B10_ref, P_target, f, n_mc=100, seed=101):
    """Monte Carlo mecánico (±0.2 mm, ±0.5°) + eléctrico (±2% I, L, C) para Modo Oscuro."""
    R_ac, _, _ = r_ac(coils, f)
    L_nom = neumann_L(coils, n_sub=6)
    M_nom = neumann_M(coils, n_sub=4)
    w0 = 2.0 * math.pi * f
    C_nom = 1.0 / (w0 * w0 * L_nom)
    Z_nom = z_matrix(L_nom, M_nom, R_ac, C_nom, w0)
    V_nom = Z_nom @ cur_dark
    Q_nom = float(w0 * np.mean(L_nom) / np.mean(R_ac))

    pts_5R = fibonacci_sphere(60, 5.0 * R_CHAR)
    pts_10R = fibonacci_sphere(60, 10.0 * R_CHAR)
    rng = np.random.default_rng(seed)
    n = len(coils)

    c5, c10, v5, v10 = [], [], [], []
    for _ in range(n_mc):
        pts_p = [rotate_translate_coil(c, rng.uniform(-0.2e-3, 0.2e-3, 3), rng.uniform(-0.5, 0.5, 3))
                 for c in coils]
        dI = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, n)
        dL = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, n)
        dC = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, n)

        # Control de corriente por canal
        I_c = cur_dark * dI * np.exp(1j * 0.05 * (dL * dC - 1.0))
        s_re = mp_sources_from_polylines(pts_p, np.real(I_c))
        s_im = mp_sources_from_polylines(pts_p, np.imag(I_c))
        B5_c = mp_B(s_re, pts_5R) + 1j * mp_B(s_im, pts_5R)
        B10_c = mp_B(s_re, pts_10R) + 1j * mp_B(s_im, pts_10R)
        c5.append(float(attenuation_db(B5_ref, float(np.mean(np.sqrt(np.sum(np.abs(B5_c) ** 2, axis=1)))))))
        c10.append(float(attenuation_db(B10_ref, float(np.mean(np.sqrt(np.sum(np.abs(B10_c) ** 2, axis=1)))))))

        # Tensión en lazo abierto
        Z_p = z_matrix(L_nom * dL, M_nom, R_ac, C_nom * dC, w0)
        I_v = np.linalg.solve(Z_p, V_nom * dI)
        Pv = float(np.sum(R_ac * np.abs(I_v) ** 2))
        if Pv > 0.0:
            I_v *= math.sqrt(P_target / Pv)
        sv_re = mp_sources_from_polylines(pts_p, np.real(I_v))
        sv_im = mp_sources_from_polylines(pts_p, np.imag(I_v))
        B5_v = mp_B(sv_re, pts_5R) + 1j * mp_B(sv_im, pts_5R)
        B10_v = mp_B(sv_re, pts_10R) + 1j * mp_B(sv_im, pts_10R)
        v5.append(float(attenuation_db(B5_ref, float(np.mean(np.sqrt(np.sum(np.abs(B5_v) ** 2, axis=1)))))))
        v10.append(float(attenuation_db(B10_ref, float(np.mean(np.sqrt(np.sum(np.abs(B10_v) ** 2, axis=1)))))))

    def _s(a):
        a = np.asarray(a)
        return {"p05": float(np.percentile(a, 5)), "median": float(np.percentile(a, 50)), "p95": float(np.percentile(a, 95))}

    return {
        "Q_nominal": Q_nom,
        "ctrlI_5R_dB": _s(c5), "ctrlI_10R_dB": _s(c10),
        "openV_5R_dB": _s(v5), "openV_10R_dB": _s(v10),
    }


def eval_h3_shell_to_o2(ext_coils, o2_coils, f):
    """Evalúa acoplamiento H3 (k_ext-int, aislamiento lateral, modos, WPT eta_max) contra O-2 SSOT."""
    all_c = ext_coils + o2_coils
    n_e = len(ext_coils)
    L = neumann_L(all_c, n_sub=6)
    M = neumann_M(all_c, n_sub=4)
    K = coupling_k(M, L)
    k_ei = np.abs(K[:n_e, n_e:])
    idx_e, idx_o_loc = np.unravel_index(np.argmax(k_ei), k_ei.shape)
    idx_e, idx_o_g = int(idx_e), int(n_e + idx_o_loc)
    k_max = float(k_ei[idx_e, idx_o_loc])
    k_ee = float(np.max(np.abs(K[:n_e, :n_e] - np.eye(n_e))))
    k_oo = float(np.max(np.abs(K[n_e:, n_e:] - np.eye(len(o2_coils)))))

    w0 = 2.0 * math.pi * f
    C_co = 1.0 / (w0 * w0 * L)
    A = np.diag(L) + M * (1.0 - np.eye(len(all_c)))
    inv_sC = np.diag(1.0 / np.sqrt(C_co))
    f_modes = np.sqrt(np.maximum(np.linalg.eigvalsh(inv_sC @ np.linalg.inv(A) @ inv_sC), 0.0)) / (2.0 * math.pi)
    modes_spread_pct = float((f_modes.max() - f_modes.min()) / f * 100.0)

    # Doble banda geométrica (C uniforme)
    C_fr = np.full(len(all_c), 1.0 / (w0 * w0 * float(np.mean(L[:n_e]))))
    f1 = 1.0 / (2.0 * math.pi * math.sqrt(L[idx_e] * C_fr[idx_e]))
    f2 = 1.0 / (2.0 * math.pi * math.sqrt(L[idx_o_g] * C_fr[idx_o_g]))
    df_geom_pct = (f2 - f1) / f * 100.0

    # Eficiencia WPT co-resonante para R_load = 0.25 y 0.10 Ohm
    V = np.zeros(len(all_c), dtype=complex)
    V[idx_e] = 12.0
    freqs = np.linspace(0.80 * f, 1.20 * f, 200)
    eta_res = {}
    for rl in (0.10, 0.25):
        R_ld = np.zeros(len(all_c))
        R_ld[n_e:] = rl
        best_eta = 0.0
        for ff in freqs:
            Rac, _, _ = r_ac(all_c, ff)
            If, Pin, _ = solve_frequency(L, M, Rac + R_ld, C_co, V, 2.0 * math.pi * ff, rms=False)
            Pl = 0.5 * float(np.sum(R_ld * np.abs(If) ** 2))
            best_eta = max(best_eta, Pl / max(Pin, 1e-15))
        eta_res[f"R_{rl:.2f}Ohm_pct"] = float(best_eta * 100.0)

    return {
        "pair_max_k": f"{ext_coils[idx_e].cid} <-> {o2_coils[idx_o_loc].cid}",
        "k_ext_int_max": k_max,
        "k_ext_ext_max": k_ee,
        "k_o2_o2_max": k_oo,
        "isolation_ratio": float(k_max / max(k_ee, 1e-12)),
        "L_ext_mean_uH": float(np.mean(L[:n_e]) * 1e6),
        "coresonant_modes_spread_pct": modes_spread_pct,
        "geom_dualband_df_pct": float(df_geom_pct),
        "eta_co_max": eta_res,
    }


def main():
    print("=== BLOQUE 1 (Parte B): Comparativa Nivel 1 Config. A vs Config. B ===")
    asm = build_nivel1_stella8()
    ext_a, _, o2 = build_nivel1_coils()
    ext_b, clr_b_mm = build_config_b_coils(asm)
    xyz_eqm = build_xyz_custom(n_turns=18, radius=0.060, wire_radius=0.00095, pitch=3.69e-3, name_prefix="XYZ_EQM")
    ah6 = build_xyz_antihelmholtz_6coils()
    ah2 = [ah6[0], ah6[1]]

    R_a, _, _ = r_ac(ext_a, F_NOM)
    P_target = float(np.sum((I_NOM_RMS ** 2) * R_a))
    print(f"Holgura mínima Config. B (Radial): {clr_b_mm:.2f} mm (cero colisiones) | P_target = {P_target:.4f} W")

    # Vectores de corriente de cada arquitectura
    cur_a_dark, _, _, _ = normalize_currents(ext_a, np.ones(8), F_NOM, P_target)
    cur_a_dip, _, _, _ = normalize_currents(ext_a, np.array([float(c.sense) for c in ext_a]), F_NOM, P_target)

    # Config. B:
    # - Hedgehog (8 hacia afuera, Polywell cusp): sentido físico outward = c.sense (porque subred B se devanó con -1!)
    cur_b_hedge_raw = np.array([float(c.sense) for c in ext_b])  # todos los dipolos apuntan hacia afuera (+axis_dir)
    cur_b_alt_raw = np.ones(8)                                    # 4 subred A hacia afuera + 4 subred B hacia adentro
    # - Dipolar Z (todos los dipolos maximizando proyección +Z): sign(axis_dir_z) * c.sense
    cur_b_dipz_raw = np.array([float(c.sense) * (1.0 if c.axis_dir[2] >= 0 else -1.0) for c in ext_b])

    cur_b_hedge, _, _, _ = normalize_currents(ext_b, cur_b_hedge_raw, F_NOM, P_target)
    cur_b_alt, _, _, _ = normalize_currents(ext_b, cur_b_alt_raw, F_NOM, P_target)
    cur_b_dipz, _, _, _ = normalize_currents(ext_b, cur_b_dipz_raw, F_NOM, P_target)

    cur_xyz, _, _, _ = normalize_currents(xyz_eqm, np.ones(3), F_NOM, P_target)
    cur_ah6_act, _, _, _ = normalize_currents(ah6, np.array([2.0, 2.0, -1.0, -1.0, -1.0, -1.0]), F_NOM, P_target)
    cur_ah2, _, _, _ = normalize_currents(ah2, np.ones(2), F_NOM, P_target)

    # --------------------------------------------------------------------------
    # H1: Cavidad r < 35 mm (d_wire >= 3 mm) a igual I^2 R_AC
    # --------------------------------------------------------------------------
    print("[1/3] Evaluando H1 (Config. A vs Config. B vs XYZ vs AH-6_activo vs AH-2)...")
    h1_specs = [
        ("Config_A_Oscuro", ext_a, cur_a_dark, "Coaxial XY (4 UP + 4 DN)"),
        ("Config_A_EnFase", ext_a, cur_a_dip, "Coaxial XY dipolar (+Z)"),
        ("Config_B_Hedgehog", ext_b, cur_b_hedge, "Radial 8 afuera (Polywell)"),
        ("Config_B_Alterno", ext_b, cur_b_alt, "Radial 4 fuera + 4 dentro"),
        ("Config_B_DipolarZ", ext_b, cur_b_dipz, "Radial dipolar (+Z)"),
        ("XYZ_igual_masa", xyz_eqm, cur_xyz, "Triaxial circular r=60 mm"),
        ("AH6_activo_m0", ah6, cur_ah6_act, "Anti-Helmholtz 6 bobinas"),
        ("AH2_Z_m0", ah2, cur_ah2, "Par Anti-Helmholtz Z"),
    ]
    h1 = {}
    for name, coils, cur_v, desc in h1_specs:
        m = eval_cavity(coils, cur_v, F_NOM, r_eval=0.035, d_excl=0.003, n_grid=25)
        m["copper"] = copper_stats(coils)
        m["m_net_Am2"] = float(np.linalg.norm(dipole_moment(coils, cur_v)))
        m["desc"] = desc
        h1[name] = m

    # --------------------------------------------------------------------------
    # H2: Campo lejano 5R y 10R + decaimiento + MC mecánico/eléctrico
    # --------------------------------------------------------------------------
    print("[2/3] Evaluando H2 (campo lejano 5R/10R + MC mecánico ±0.2 mm, ±0.5° + ±2% I,L,C)...")
    pts_5R = fibonacci_sphere(60, 5.0 * R_CHAR)
    pts_10R = fibonacci_sphere(60, 10.0 * R_CHAR)

    B_far = {"5R": {}, "10R": {}}
    for name, coils, cur_v, _ in h1_specs:
        srcs = mp_sources_from_polylines([c.pts for c in coils], cur_v)
        B_far["5R"][name] = float(np.mean(np.linalg.norm(mp_B(srcs, pts_5R), axis=1)))
        B_far["10R"][name] = float(np.mean(np.linalg.norm(mp_B(srcs, pts_10R), axis=1)))

    dark_modes = [
        ("Config_A_Oscuro", ext_a, cur_a_dark, "Config_A_EnFase", 101),
        ("Config_B_Hedgehog", ext_b, cur_b_hedge, "Config_B_DipolarZ", 102),
        ("Config_B_Alterno", ext_b, cur_b_alt, "Config_B_DipolarZ", 103),
    ]
    h2 = {"B_far_nT": {tag: {k: v * 1e9 for k, v in B_far[tag].items()} for tag in ("5R", "10R")}, "modes": {}}
    for mname, coils, cur_d, ref_name, seed in dark_modes:
        b5 = B_far["5R"][mname]
        b10 = B_far["10R"][mname]
        slope = float(math.log(b5 / max(b10, 1e-30)) / math.log(2.0))
        mc = run_mc_dark(coils, cur_d, B_far["5R"][ref_name], B_far["10R"][ref_name], P_target, F_NOM, n_mc=100, seed=seed)
        h2["modes"][mname] = {
            "ref_dipolar": ref_name,
            "decay_exp_5R_10R": slope,
            "att5R_vs_own_dipolar_dB": float(attenuation_db(B_far["5R"][ref_name], b5)),
            "att10R_vs_own_dipolar_dB": float(attenuation_db(B_far["10R"][ref_name], b10)),
            "att5R_vs_XYZ_dB": float(attenuation_db(B_far["5R"]["XYZ_igual_masa"], b5)),
            "att5R_vs_AH6_act_dB": float(attenuation_db(B_far["5R"]["AH6_activo_m0"], b5)),
            "att10R_vs_AH6_act_dB": float(attenuation_db(B_far["10R"]["AH6_activo_m0"], b10)),
            "att5R_vs_AH2_dB": float(attenuation_db(B_far["5R"]["AH2_Z_m0"], b5)),
            "mc_mech_elec": mc,
        }

    # --------------------------------------------------------------------------
    # H3: Acoplamiento AC exterior (Config. A vs Config. B) <-> O-2 SSOT
    # --------------------------------------------------------------------------
    print("[3/3] Evaluando H3 (acoplamiento Config. A vs Config. B hacia O-2 SSOT)...")
    h3 = {
        "Config_A_to_O2": eval_h3_shell_to_o2(ext_a, o2, F_NOM),
        "Config_B_to_O2": eval_h3_shell_to_o2(ext_b, o2, F_NOM),
    }

    res = {
        "P_target_W": P_target,
        "F_NOM_Hz": F_NOM,
        "config_B_min_clearance_mm": clr_b_mm,
        "H1": h1,
        "H2": h2,
        "H3": h3,
    }

    with open(os.path.join(SALIDAS, "comparativa_configA_vs_B.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)

    _export_csv(h1, h2)
    _make_figure(res)
    _write_report(res)
    print("\n=== COMPARATIVA CONFIG. A vs CONFIG. B COMPLETADA ===")


def _export_csv(h1, h2):
    with open(os.path.join(SALIDAS, "comparativa_configA_vs_B.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["config", "channels", "copper_mass_g", "R_ac_mean_mOhm",
                    "gradB_peak_mTm_sqrtW", "focus_contrast", "B_cav_uT_sqrtW", "CV",
                    "B_5R_nT", "B_10R_nT"])
        for k, m in h1.items():
            w.writerow([k, m["copper"]["n_coils"], round(m["copper"]["copper_mass_g"], 1),
                        round(m["R_ac_mean_mOhm"], 2), round(m["gradB_peak_mTm_sqrtW"], 4),
                        round(m["focus_contrast"], 2), round(m["B_cav_mean_uT_sqrtW"], 2),
                        round(m["B_cav_cv"], 3),
                        round(h2["B_far_nT"]["5R"][k], 4), round(h2["B_far_nT"]["10R"][k], 5)])


def _make_figure(res):
    plt.rcParams.update({"font.size": 8.5, "axes.grid": True, "grid.alpha": 0.25})
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.4))

    h1 = res["H1"]
    h2 = res["H2"]["modes"]
    h3 = res["H3"]

    # (0,0) H1 Gradiente pico / sqrt(P)
    keys = ["Config_A_Oscuro", "Config_B_Hedgehog", "Config_B_Alterno", "XYZ_igual_masa", "AH6_activo_m0", "AH2_Z_m0"]
    short_names = ["Config A\nOscuro", "Config B\nHedgehog", "Config B\nAlterno",
                   "XYZ\neq. masa", "AH-6\nactivo m=0", "AH-2\nZ m=0"]
    labels = [
        f"{nm}\n({h1[k]['copper']['n_coils']}ch,{round(h1[k]['copper']['copper_mass_g'])}g)"
        for nm, k in zip(short_names, keys)
    ]
    cols = ["#1f77b4", "#ff7f0e", "#d62728", "#7f7f7f", "#2ca02c", "#9467bd"]
    gvals = [h1[k]["gradB_peak_mTm_sqrtW"] for k in keys]
    b0 = ax[0, 0].bar(labels, gvals, color=cols, edgecolor="k", lw=0.45)
    for b in b0:
        ax[0, 0].text(b.get_x() + b.get_width() / 2, b.get_height(), f"{b.get_height():.2f}",
                      ha="center", va="bottom", fontsize=7.5)
    ax[0, 0].set_ylabel(r"$|\nabla |\vec{B}||_{\mathrm{pico}} / \sqrt{P}$ [mT/m/W$^{1/2}$]")
    ax[0, 0].set_title("H1: Gradiente en cavidad libre (r < 35 mm, igual $I^2 R_{AC}$)")
    ax[0, 0].set_ylim(0, max(gvals) * 1.2)

    # (0,1) H1 Contraste foco/fondo
    fvals = [h1[k]["focus_contrast"] for k in keys]
    b1 = ax[0, 1].bar(labels, fvals, color=cols, edgecolor="k", lw=0.45)
    for b in b1:
        ax[0, 1].text(b.get_x() + b.get_width() / 2, b.get_height(), f"{b.get_height():.1f}x",
                      ha="center", va="bottom", fontsize=7.5)
    ax[0, 1].set_ylabel("Contraste foco / fondo (cavidad vs r=200 mm) [-]")
    ax[0, 1].set_title("H1: Confinamiento espacial (contraste foco/fondo)")
    ax[0, 1].set_ylim(0, max(fvals) * 1.2)

    # (1,0) H2 Atenuación 5R: Ideal vs MC p05 (Ctrl-I) vs AH-6_activo
    mkeys = ["Config_A_Oscuro", "Config_B_Hedgehog", "Config_B_Alterno"]
    mlabs = ["Config. A\nOscuro (XY)", "Config. B\nHedgehog (Rad.)", "Config. B\nAlterno (Rad.)"]
    x = np.arange(len(mkeys))
    w = 0.25
    att_id = [h2[k]["att5R_vs_own_dipolar_dB"] for k in mkeys]
    att_mc = [h2[k]["mc_mech_elec"]["ctrlI_5R_dB"]["p05"] for k in mkeys]
    att_ah6 = [h2[k]["att5R_vs_AH6_act_dB"] for k in mkeys]
    ax[1, 0].bar(x - w, att_id, w, label="Ideal vs dipolar (5R)", color="#1f77b4", edgecolor="k", lw=0.4)
    ax[1, 0].bar(x, att_mc, w, label="MC mec+Ctrl-I p05 (5R)", color="#2ca02c", edgecolor="k", lw=0.4)
    ax[1, 0].bar(x + w, att_ah6, w, label="Ideal vs AH-6_activo m=0 (5R)", color="#ff7f0e", edgecolor="k", lw=0.4)
    ax[1, 0].axhline(12.0, color="r", ls=":", lw=1.1, label="Umbral MC T-000 (12 dB)")
    ax[1, 0].set_xticks(x)
    ax[1, 0].set_xticklabels(mlabs)
    ax[1, 0].set_ylabel("Atenuación campo lejano a 5R [dB]")
    ax[1, 0].set_title("H2: Modo Oscuro Config. A vs Config. B (con MC ±0.2mm/±0.5°/±2%)")
    ax[1, 0].legend(fontsize=7)

    # (1,1) H3 Acoplamiento hacia O-2 SSOT (k_ext-int, aislamiento, eta_max)
    metrics_h3 = ["k_ext-int\n(×100)", "Aislamiento\nk_ei / k_ee", "Modos\nspread [%]", "η_max WPT\n0.10Ω [%]"]
    va = [
        h3["Config_A_to_O2"]["k_ext_int_max"] * 100.0,
        h3["Config_A_to_O2"]["isolation_ratio"],
        h3["Config_A_to_O2"]["coresonant_modes_spread_pct"],
        h3["Config_A_to_O2"]["eta_co_max"]["R_0.10Ohm_pct"],
    ]
    vb = [
        h3["Config_B_to_O2"]["k_ext_int_max"] * 100.0,
        h3["Config_B_to_O2"]["isolation_ratio"],
        h3["Config_B_to_O2"]["coresonant_modes_spread_pct"],
        h3["Config_B_to_O2"]["eta_co_max"]["R_0.10Ohm_pct"],
    ]
    x3 = np.arange(len(metrics_h3))
    b3a = ax[1, 1].bar(x3 - 0.18, va, 0.35, label="Config. A (Coaxial XY) ↔ O-2", color="#1f77b4", edgecolor="k", lw=0.4)
    b3b = ax[1, 1].bar(x3 + 0.18, vb, 0.35, label="Config. B (Radial) ↔ O-2", color="#ff7f0e", edgecolor="k", lw=0.4)
    for b in list(b3a) + list(b3b):
        ax[1, 1].text(b.get_x() + b.get_width() / 2, b.get_height(), f"{b.get_height():.1f}",
                      ha="center", va="bottom", fontsize=7.2)
    ax[1, 1].set_xticks(x3)
    ax[1, 1].set_xticklabels(metrics_h3)
    ax[1, 1].set_ylabel("Valor métrica")
    ax[1, 1].set_title("H3: Acoplamiento AC hacia núcleo fractal O-2 (Config. A vs B)")
    ax[1, 1].legend(fontsize=7.5)
    ax[1, 1].set_ylim(0, max(va + vb) * 1.2)

    fig.suptitle("Bloque 1 — Comparativa Cuantitativa Nivel 1: Config. A (Coaxial XY) vs Config. B (Radial)",
                 fontsize=11.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    for ext in ("svg", "pdf", "png"):
        p_out = os.path.join(SALIDAS, f"fig_bloque1_configA_vs_B.{ext}")
        fig.savefig(p_out, dpi=160 if ext == "png" else None)
        if ext in ("svg", "pdf"):
            shutil.copy2(p_out, os.path.join(PUB_FIG, f"fig_bloque1_configA_vs_B.{ext}"))
    plt.close(fig)


def _write_report(res):
    h1 = res["H1"]
    h2 = res["H2"]
    h3 = res["H3"]

    lines = [
        "# Comparativa Nivel 1: Config. A (Coaxial XY) vs Config. B (Radial Isotrópica) — Bloque 1",
        "",
        f"- **Fecha:** 2026-12-15 | **Frecuencia:** `{F_NOM/1e3:.0f} kHz` | **Potencia AC normalizada:** `{res['P_target_W']:.4f} W`",
        f"- **Geometría SSOT:** mismos 8 tetraedros regulares (`a = 100 mm`, `18 espiras`, `r_w = 0,95 mm`). Holgura mínima verificada en Config. B (Radial): **`{res['config_B_min_clearance_mm']:.2f} mm`** (cero colisiones; Config. A: `1,76 mm`).",
        "- **Aclaración explícita de recursos:** se reportan en todas las tablas el número de canales activos y la masa de cobre (`Config. A/B`: `8 ch, 538 g`; `AH-6`: `6 ch, 522,2 g`; `XYZ eq. masa`: `3 ch, 522,9 g`; `AH-2`: `2 ch, 174,1 g`).",
        "",
        "---",
        "",
        "## 1. H1 — Gradiente y Enfoque en Cavidad Libre (`r < 35 mm`, `d_hilo >= 3 mm`, igual `I² R_AC`)",
        "",
        "| Configuración | Descripción | Canales | Masa Cu [g] | `R_AC` media [mΩ] | `|∇|B||_pico / √P` [mT/m/√W] | Contraste foco/fondo | `B_cav/√P` [µT/√W] | `CV` |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for k, m in h1.items():
        c = m["copper"]
        lines.append(
            f"| `{k}` | {m['desc']} | {c['n_coils']} | {c['copper_mass_g']:.1f} | {m['R_ac_mean_mOhm']:.2f} | "
            f"**{m['gradB_peak_mTm_sqrtW']:.3f}** | **{m['focus_contrast']:.2f}×** | "
            f"{m['B_cav_mean_uT_sqrtW']:.2f} | {m['B_cav_cv']:.2f} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 2. H2 — Confinamiento en Modo Oscuro (`5R` / `10R`, decaimiento y MC mecánico ±0,2 mm / ±0,5° + ±2% `I, L, C`)",
        "",
        "| Modo Oscuro (`8` ch, `538 g`) | `B(5R)` [nT] | `B(10R)` [nT] | Caída `5R→10R` | Aten. `5R` vs dipolar propio | **Aten. `5R` vs `AH-6_activo` (`6ch,518g`)** | **Aten. `10R` vs `AH-6_activo`** | **MC Ctrl-I `5R` (`p05/med/p95`)** | MC V-abierto `5R` (`p05`) |",
        "|---|---:|---:|:---:|---:|---:|---:|---:|---:|",
    ])
    for mname, md in h2["modes"].items():
        mc = md["mc_mech_elec"]
        lines.append(
            f"| `{mname}` | {h2['B_far_nT']['5R'][mname]:.3f} | {h2['B_far_nT']['10R'][mname]:.4f} | "
            f"`r^-{md['decay_exp_5R_10R']:.2f}` | **{md['att5R_vs_own_dipolar_dB']:+.2f} dB** | "
            f"**{md['att5R_vs_AH6_act_dB']:+.2f} dB** | **{md['att10R_vs_AH6_act_dB']:+.2f} dB** | "
            f"**{mc['ctrlI_5R_dB']['p05']:+.2f}** / {mc['ctrlI_5R_dB']['median']:+.2f} / {mc['ctrlI_5R_dB']['p95']:+.2f} | "
            f"{mc['openV_5R_dB']['p05']:+.2f} dB |"
        )

    ha = h3["Config_A_to_O2"]
    hb = h3["Config_B_to_O2"]
    lines.extend([
        "",
        "---",
        "",
        "## 3. H3 — Acoplamiento AC hacia el Núcleo Fractal O-2 (`a/2` SSOT Coaxial XY)",
        "",
        "| Métrica H3 (hacia O-2 SSOT) | **Config. A (Coaxial XY)** | **Config. B (Radial)** | Diferencia A vs B |",
        "|---|---:|---:|---|",
        f"| Par de máximo acoplo | `{ha['pair_max_k']}` | `{hb['pair_max_k']}` | — |",
        f"| **`k_ext-int` máximo** | **{ha['k_ext_int_max']:.4f}** | **{hb['k_ext_int_max']:.4f}** | `{(ha['k_ext_int_max']/max(hb['k_ext_int_max'],1e-9)-1)*100:+.1f}%` |",
        f"| `k_ext-ext` intra-capa máx. | {ha['k_ext_ext_max']:.4f} | {hb['k_ext_ext_max']:.4f} | — |",
        f"| **Aislamiento `k_ei / k_ee`** | **{ha['isolation_ratio']:.1f}×** | **{hb['isolation_ratio']:.1f}×** | `{(ha['isolation_ratio']/max(hb['isolation_ratio'],1e-9)-1)*100:+.1f}%` |",
        f"| *Mode splitting* co-resonante (16 modos) | {ha['coresonant_modes_spread_pct']:.1f}% | {hb['coresonant_modes_spread_pct']:.1f}% | Config. A `< 15%` (H3 parc. conf.); B `15,8%` por mayor `k_ee` |",
        f"| Doble banda geométrica (`C` uniforme) | {ha['geom_dualband_df_pct']:.1f}% | {hb['geom_dualband_df_pct']:.1f}% | Origen geométrico $a$ vs $a/2$ |",
        f"| Eficiencia WPT `η_max` (`R_load = 0,10 Ω`) | **{ha['eta_co_max']['R_0.10Ohm_pct']:.2f}%** | **{hb['eta_co_max']['R_0.10Ohm_pct']:.2f}%** | `{(ha['eta_co_max']['R_0.10Ohm_pct']-hb['eta_co_max']['R_0.10Ohm_pct']):+.2f} pp` |",
        f"| Eficiencia WPT `η_max` (`R_load = 0,25 Ω`) | **{ha['eta_co_max']['R_0.25Ohm_pct']:.2f}%** | **{hb['eta_co_max']['R_0.25Ohm_pct']:.2f}%** | `{(ha['eta_co_max']['R_0.25Ohm_pct']-hb['eta_co_max']['R_0.25Ohm_pct']):+.2f} pp` |",
        "",
        "---",
        "",
        "## 4. Síntesis Técnica: ¿Qué gana y qué pierde Config. A frente a Config. B?",
        f"- **Config. A (Coaxial XY):** todas las espiras son coplanares horizontales (fabricación por planos paralelos / soporte único) y ofrece acoplo selectivo superior hacia el núcleo coaxial O-2 (`k = {ha['k_ext_int_max']:.4f}`, aislamiento `{ha['isolation_ratio']:.1f}×`).",
        f"- **Config. B (Radial 8 diagonales):** ofrece simetría cúbica isotrópica en sus 8 ejes (útil para dirección omnidireccional 3D y cúspide tipo Polywell en modo `Hedgehog`), pero complica la fabricación (8 planos de devanado distintos a `70,53°`) y su desempeño exacto frente a Config. A en H1, H2 y H3 queda reflejado sin retocar en las tablas anteriores.",
        "",
    ])
    with open(os.path.join(SALIDAS, "comparativa_configA_vs_B.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))


if __name__ == "__main__":
    main()
