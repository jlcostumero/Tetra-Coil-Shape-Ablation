# -*- coding: utf-8 -*-
"""
Tabla de verificación multipolar y por bobina (SSOT) para TC-2026-02 (T-199 v3).

Calcula desde el SSOT (core/circular_coils.py + core/geometry_core.py +
simulacion/em_core.py) las normas exactas de: dipolo |m|/I, tensor cuadrupolar
||T_quad||_F (5 componentes, junto a Q_zz/I) y tensor octupolar ||T_oct||_F
(7 componentes) para V0-A, V1-A, V2-A (uncentred), V2-A (centred) y V2-B.

Convenciones de multipolos magnéticos de corriente sobre polilíneas CERRADAS
(la convención que validó el revisor externo):
  Dipolo:     m_i   = sum_k I_k * 0.5 * sum_segments (r x dr)_i          [cm^2, 1e4]
  Cuadrupolo: Q_ij  = sum_k I_k * sum_segments r_i * m_j,  con m_j = 0.5 (r x dr)_j
              por segmento. En particular Q_zz = sum z_mid * 0.5 (r x dr)_z. [cm^3, 1e6]
  Octupolo:   O_klm = sum_k I_k * sum_segments r_k r_l m_m (simetrizado sobre
              permutaciones de índices).                                    [cm^4, 1e8]

Correcciones v3 (UMO-1 + Claude):
  (a) Standalone: PROG_ROOT robusto (detecta paquete plano del zip).
  (b) Lazo cerrado exacto en TODAS las variantes: V0-A usa retorno coaxial 'axis'
      (cero hueco abierto de 70.87 mm) -> |m|/I ~ 1.05 cm^2, NO 2034.9.
  (c) Polaridad correcta en V2-B: excitación Hedgehog real I = c.sense (+1 A / -1 B),
      NO +1 uniforme -> ||T_oct||_F = 0.00 cm^4 exacto por simetría de inversión.
  (d) Desplazamiento correcto de V2-A (uncentred): subred A por +q_shift y subred B
      por -q_shift (NO +q_shift en ambas). Asserts: Q_zz/I ~ +134.42 cm^3 y
      ||T_quad||_F ~ 164.63 cm^3, con ||T_quad||_F >= |Q_zz/I|.
  (e) Unidades: dipolo cm^2 (1e4), cuadrupolo cm^3 (1e6), octupolo cm^4 (1e8).
      Subtabla explícita por bobina (z_i, A_z,i) para V2-A centrada vs sin centrar.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

STUDY_DIR = Path(__file__).resolve().parent.parent
# PROG_ROOT robusto: en el repo real el estudio vive en studies/<ID>/ (2 niveles bajo la
# raíz); en el paquete plano (zip de release) el estudio ES la raíz y core/ está en
# STUDY_DIR. Se elige el directorio que contiene core/.
_cand = STUDY_DIR.parent.parent
PROG_ROOT = _cand if (_cand / "core").is_dir() else STUDY_DIR
if str(PROG_ROOT) not in sys.path:
    sys.path.insert(0, str(PROG_ROOT))

from core.geometry_core import build_nivel1_stella8               # noqa: E402
from core.circular_coils import build_circular_stella_assembly     # noqa: E402
from simulacion.em_core import Coil, build_nivel1_coils            # noqa: E402


# ------------------------------------------------------------------------------
# Construcción de polilíneas CERRADAS (lazo exacto, div J = 0)
# ------------------------------------------------------------------------------
def v0a_coils():
    """V0-A: 8 pirámides con retorno coaxial 'axis' (build_nivel1_coils del SSOT).

    El retorno 'axis' cierra el lazo por el eje central de cada pirámide, eliminando
    el hueco abierto de 70.87 mm del winding crudo. |m|/I resultante ~ 1.05 cm^2.
    """
    ext, _, _ = build_nivel1_coils()
    return ext


def circular_closed_polylines(asm, shift_a=0.0, shift_b=0.0):
    """Polilíneas cerradas de una variante circular: winding + coaxial_return_pts[1:].

    shift_a / shift_b desplazan las subredes A / B en z (para reconstruir el anclaje
    ingenuo sin centrar de V2-A: A por +q_shift, B por -q_shift).
    """
    polys = []
    for c in asm.coils:
        pts = np.asarray(c.winding_pts, dtype=float).copy()
        ret = np.asarray(c.coaxial_return_pts, dtype=float).copy()
        s = shift_a if c.subred == "A" else shift_b
        pts[:, 2] += s
        ret[:, 2] += s
        closed = np.vstack([pts, ret[1:]])
        polys.append((closed, float(c.winding_sense), c))
    return polys


def v0a_closed_polylines(coils):
    """Polilíneas cerradas de V0-A (Coil.pts ya cerrado con retorno 'axis')."""
    return [(np.asarray(c.pts, dtype=float), float(c.sense), c) for c in coils]


# ------------------------------------------------------------------------------
# Tensores multipolares (convención del revisor externo)
# ------------------------------------------------------------------------------
def multipole_tensors(polys):
    """Multipolos de corriente sobre polilíneas cerradas, ponderados por I_k = sense_k.

    V0-A / V1-A / V2-A usan excitación axial uniforme (I = +1 en todas las bobinas);
    V2-B usa la excitación Hedgehog real (I = c.sense = +1 subred A / -1 subred B).
    El signo del dipolo ya está contenido en dr (sentido de la espira), por lo que NO
    se multiplica por sense para las variantes axiales; para V2-B se pondera por I_k.
    """
    m = np.zeros(3)
    Q = np.zeros((3, 3))
    O = np.zeros((3, 3, 3))
    for pts, _sense, _c in polys:
        r_mid = 0.5 * (pts[:-1] + pts[1:])
        dr = np.diff(pts, axis=0)
        m_seg = 0.5 * np.cross(r_mid, dr)          # dipolo por segmento (3,)
        m += m_seg.sum(axis=0)
        Q += np.einsum("ni,nj->ij", r_mid, m_seg)
        O += np.einsum("ni,nj,nk->ijk", r_mid, r_mid, m_seg)
    # Simetrización exacta (T-199 v4, UMO-3): el cuadrupolo se simetriza
    # Q_sym = 0.5*(Q + Q.T) y se le quita la traza (parte trazaless de 5 comp.);
    # el octupolo se promedia sobre las 6 permutaciones de índices y se le quita
    # la traza (tensor completamente simétrico sin traza de 7 comp.).
    Q = _sym_traceless(Q)
    O = _sym_traceless(O)
    return m, Q, O


def multipole_tensors_weighted(polys, weights):
    """Igual que multipole_tensors pero ponderando cada bobina por weights[k] (= I_k).

    Se usa para V2-B (excitación Hedgehog real I = c.sense).
    """
    m = np.zeros(3)
    Q = np.zeros((3, 3))
    O = np.zeros((3, 3, 3))
    for (pts, _sense, _c), w in zip(polys, weights):
        r_mid = 0.5 * (pts[:-1] + pts[1:])
        dr = np.diff(pts, axis=0)
        m_seg = w * 0.5 * np.cross(r_mid, dr)
        m += m_seg.sum(axis=0)
        Q += np.einsum("ni,nj->ij", r_mid, m_seg)
        O += np.einsum("ni,nj,nk->ijk", r_mid, r_mid, m_seg)
    Q = _sym_traceless(Q)
    O = _sym_traceless(O)
    return m, Q, O


def _sym_traceless(T):
    """Simetriza un tensor de orden 2 o 3 sobre todas las permutaciones de índices
    y le resta la traza (parte trazaless).

    Orden 2: Q_sym = 0.5*(Q + Q.T); trazaless Q_sym - (tr(Q)/3)*I  (5 comp.).
    Orden 3: media sobre las 6 permutaciones de itertools.permutations((0,1,2));
    trazaless O - sum_k (tr_k(O)/5)*e_k  (7 comp.), con tr_k(O) = sum_i O[i,i,k].
    """
    if T.ndim == 2:
        Ts = 0.5 * (T + T.T)
        return Ts - (np.trace(Ts) / 3.0) * np.eye(3)
    # Orden 3
    from itertools import permutations
    Os = np.zeros_like(T)
    for p in permutations((0, 1, 2)):
        Os += np.transpose(T, p)
    Os /= 6.0
    tr = np.array([np.trace(Os[:, :, k]) for k in range(3)])  # tr_k = sum_i O[i,i,k]
    Out = Os.copy()
    for k in range(3):
        e_k = np.zeros(3)
        e_k[k] = 1.0
        Out -= (tr[k] / 5.0) * np.einsum("i,j,k->ijk", e_k, e_k, e_k)
    return Out


def norms(m, Q, O):
    """Normas de Frobenius en unidades de publicación: cm^2, cm^3, cm^4."""
    m_norm = float(np.linalg.norm(m)) * 1e4      # cm^2
    q_fro = float(np.linalg.norm(Q)) * 1e6       # cm^3
    o_fro = float(np.linalg.norm(O)) * 1e8       # cm^4
    qzz = float(Q[2, 2]) * 1e6                   # cm^3
    return m_norm, q_fro, o_fro, qzz


# ------------------------------------------------------------------------------
# Subtabla por bobina (z_i, A_z,i) para V2-A centrada vs sin centrar
# ------------------------------------------------------------------------------
def per_coil_table(asm, shift_a, shift_b, label):
    """Devuelve filas (z_i [mm], A_z,i [cm^2]) de cada bobina de V2-A."""
    rows = []
    for c in asm.coils:
        pts = np.asarray(c.winding_pts, dtype=float).copy()
        ret = np.asarray(c.coaxial_return_pts, dtype=float).copy()
        s = shift_a if c.subred == "A" else shift_b
        pts[:, 2] += s
        ret[:, 2] += s
        closed = np.vstack([pts, ret[1:]])
        r_mid = 0.5 * (closed[:-1] + closed[1:])
        dr = np.diff(closed, axis=0)
        m_seg = 0.5 * np.cross(r_mid, dr)
        az_i = float(np.sum(m_seg[:, 2])) * 1e4          # cm^2 (dipolo real por bobina)
        z_c = 0.5 * (c.z_start + c.z_end) + s            # m
        rows.append((c.coil_id, c.subred, z_c * 1e3, az_i))
    return rows


def main():
    print("=== Multipolos TC-2026-02 v3 (SSOT, convención del revisor externo) ===\n")

    # --- Construcción de las 5 variantes ---
    v0_coils = v0a_coils()
    polys_v0 = v0a_closed_polylines(v0_coils)

    asm_v1 = build_circular_stella_assembly("V1_cono_circular_eq_area")
    polys_v1 = circular_closed_polylines(asm_v1)

    asm_v2 = build_circular_stella_assembly("V2_solenoide_circular")
    q_shift = asm_v2.quadrupole_shift_m
    polys_v2c = circular_closed_polylines(asm_v2)                       # centrada
    polys_v2u = circular_closed_polylines(asm_v2, shift_a=+q_shift, shift_b=-q_shift)  # sin centrar

    asm_v2b = build_circular_stella_assembly("V2_B_solenoide_radial")
    polys_v2b = circular_closed_polylines(asm_v2b)
    w_v2b = np.array([s for (_p, s, _c) in polys_v2b])                  # I_k = c.sense

    # --- Tabla principal ---
    print(f"{'Config':22s} {'|m|/I [cm^2]':>13s} {'||T_quad||_F [cm^3]':>20s} "
          f"{'Q_zz/I [cm^3]':>14s} {'||T_oct||_F [cm^4]':>18s}")
    print("-" * 92)

    m, Q, O = multipole_tensors(polys_v0)
    r_v0 = norms(m, Q, O)
    print(f"{'V0-A (pyramid)':22s} {r_v0[0]:13.4f} {r_v0[1]:20.3f} {r_v0[3]:14.3f} {r_v0[2]:18.3f}")

    m, Q, O = multipole_tensors(polys_v1)
    r_v1 = norms(m, Q, O)
    print(f"{'V1-A (cone)':22s} {r_v1[0]:13.4f} {r_v1[1]:20.3f} {r_v1[3]:14.3f} {r_v1[2]:18.3f}")

    m, Q, O = multipole_tensors(polys_v2u)
    r_v2u = norms(m, Q, O)
    print(f"{'V2-A (uncentred)':22s} {r_v2u[0]:13.4f} {r_v2u[1]:20.3f} {r_v2u[3]:14.3f} {r_v2u[2]:18.3f}")

    m, Q, O = multipole_tensors(polys_v2c)
    r_v2c = norms(m, Q, O)
    print(f"{'V2-A (centred)':22s} {r_v2c[0]:13.4f} {r_v2c[1]:20.3f} {r_v2c[3]:14.3f} {r_v2c[2]:18.3f}")

    m, Q, O = multipole_tensors_weighted(polys_v2b, w_v2b)
    r_v2b = norms(m, Q, O)
    print(f"{'V2-B (radial, I=sense)':22s} {r_v2b[0]:13.4f} {r_v2b[1]:20.3f} {r_v2b[3]:14.3f} {r_v2b[2]:18.3f}")

    # --- Asserts de la corrección v3 (UMO-1) ---
    print("\n--- Asserts v3 ---")
    # (b) V0-A lazo cerrado: |m|/I ~ 1.05 cm^2 (NO 2034.9)
    assert abs(r_v0[0] - 1.05) < 0.05, f"V0-A |m|/I={r_v0[0]:.4f} cm^2 no ~ 1.05"
    print(f"  [OK] V0-A |m|/I = {r_v0[0]:.4f} cm^2 ~ 1.05 (lazo cerrado, retorno axis)")
    # (c) V2-B polaridad Hedgehog: ||T_oct||_F = 0.00 cm^4 exacto por simetría de inversión
    assert r_v2b[2] < 1e-6, f"V2-B ||T_oct||_F={r_v2b[2]:.3e} cm^4 no es 0"
    print(f"  [OK] V2-B ||T_oct||_F = {r_v2b[2]:.2e} cm^4 = 0 exacto (I=sense, inversión)")
    # (d) V2-A uncentred: Q_zz/I ~ +134.42 cm^3 y ||T_quad||_F ~ 164.63 cm^3
    assert abs(r_v2u[3] - 134.42) < 0.1, f"V2-A uncentred Q_zz/I={r_v2u[3]:.3f} no ~ 134.42"
    assert abs(r_v2u[1] - 164.63) < 0.1, f"V2-A uncentred ||T_quad||_F={r_v2u[1]:.3f} no ~ 164.63"
    assert r_v2u[1] >= abs(r_v2u[3]), "||T_quad||_F < |Q_zz/I|"
    print(f"  [OK] V2-A uncentred Q_zz/I = {r_v2u[3]:.3f} cm^3 ~ +134.42")
    print(f"  [OK] V2-A uncentred ||T_quad||_F = {r_v2u[1]:.3f} cm^3 ~ 164.63 (>= |Q_zz/I|)")
    # V2-A centrada: todo cero por la ley z_polar + 3 z_eq = 0
    assert r_v2c[1] < 1e-6 and abs(r_v2c[3]) < 1e-6, "V2-A centred no anula el cuadrupolo"
    print(f"  [OK] V2-A centred ||T_quad||_F = {r_v2c[1]:.2e} cm^3 = 0 (ley cuadrupolar)")
    # (e) Simetrización exacta (T-199 v4, UMO-3): ||T_quad||_F tras simetrizar
    #     Q_sym = 0.5*(Q+Q.T) y quitar traza; valores verificados por el revisor.
    assert abs(r_v0[1] - 74.3) < 0.5, f"V0-A ||T_quad||_F={r_v0[1]:.3f} no ~ 74.3"
    assert abs(r_v1[1] - 180.2) < 0.5, f"V1-A ||T_quad||_F={r_v1[1]:.3f} no ~ 180.2"
    assert abs(r_v2u[1] - 164.63) < 0.1, f"V2-A uncentred ||T_quad||_F={r_v2u[1]:.3f} no ~ 164.63"
    assert r_v2c[1] < 1e-6, "V2-A centred ||T_quad||_F no es 0"
    assert abs(r_v2b[1] - 0.23) < 0.05, f"V2-B ||T_quad||_F={r_v2b[1]:.3f} no ~ 0.23"
    print(f"  [OK] simetrización: V0-A {r_v0[1]:.1f} | V1-A {r_v1[1]:.1f} | "
          f"V2-A unc {r_v2u[1]:.2f} | V2-A cen {r_v2c[1]:.2e} | V2-B {r_v2b[1]:.3f} cm^3")

    # --- Subtabla por bobina (z_i, A_z,i) para V2-A centrada vs sin centrar ---
    print("\n--- Subtabla por bobina V2-A: (z_i, A_z,i) centrada vs sin centrar ---")
    print(f"{'Bobina':14s} {'sub':4s} {'z_c [mm] centred':>17s} {'A_z [cm^2]':>11s} "
          f"{'z_c [mm] uncentred':>19s} {'A_z [cm^2]':>11s}")
    rows_c = per_coil_table(asm_v2, 0.0, 0.0, "centred")
    rows_u = per_coil_table(asm_v2, +q_shift, -q_shift, "uncentred")
    for (cid, sub, zc, azc), (_cid2, _sub2, zu, azu) in zip(rows_c, rows_u):
        print(f"{cid:14s} {sub:4s} {zc:17.3f} {azc:11.2f} {zu:19.3f} {azu:11.2f}")

    # Cierre aritmético del revisor: 2 * (z_UP1 + 3 z_UP2)[cm] * A_z[cm^2]
    ups_u = sorted(z for (_cid, sub, z, _az) in rows_u if sub == "A")
    dev_cm = (ups_u[-1] + 3.0 * float(np.mean(ups_u[:-1]))) * 1e-1   # mm -> cm
    az_real = abs(rows_u[0][3])                                       # A_z real por bobina
    qzz_arith = 2.0 * dev_cm * az_real
    print(f"\n  A_z real por bobina (integral de dipolo) = {az_real:.2f} cm^2")
    print(f"  desviación de la ley (z_UP1 + 3 z_UP2) = {dev_cm:.3f} cm")
    print(f"  cierre aritmético Q_zz/I uncentred = 2 * {dev_cm:.3f} cm * {az_real:.2f} cm^2 "
          f"= {qzz_arith:+.2f} cm^3  (revisor: +134.42)")
    assert abs(qzz_arith - 134.42) < 0.1, f"cierre aritmético {qzz_arith:.2f} no ~ 134.42"
    print("  [OK] cierre aritmético coincide con +134.42 cm^3")

    print("\n=== FIN multipolos v3 ===")


if __name__ == "__main__":
    main()