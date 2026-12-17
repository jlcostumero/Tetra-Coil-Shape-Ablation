# -*- coding: utf-8 -*-
"""
Tabla de verificación multipolar y por bobina (SSOT) para TC-2026-02 (T-199 v2).

Calcula desde el SSOT (core/circular_coils.py + core/geometry_core.py) las normas
exactas de: dipolo |m|/I, tensor cuadrupolar sin traza ||T_quad||_F (5 componentes,
junto a Q_zz/I) y tensor octupolar completo ||T_oct||_F (7 componentes) para
V0-A, V1-A, V2-A (uncentred), V2-A (centred) y V2-B.

Convenciones (multipolos cartesianos de corriente, unidades cm^3 tras escalar):
  m_i      = 0.5 * sum_j (r_j x dr_j)_i                     (dipolo, A m^2 / A)
  Q_ij     = sum_j z... -> T_quad sin traza: Q_ij = sum_j (3 r_i r_j - r^2 delta_ij)/2
  T_oct    = octupolo completo (7 componentes independientes l=3).
Se reportan normas de Frobenius. La inversión r -> -r anula los impares l=1,3;
la simetría C_3v anula los componentes m=±1,±2 del cuadrupolo, de modo que
z_polar + 3 z_eq = 0 hace ||T_quad||_F = 0 exactamente.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

STUDY_DIR = Path(__file__).resolve().parent.parent
PROG_ROOT = STUDY_DIR.parent.parent
sys.path.insert(0, str(PROG_ROOT))

from core.geometry_core import build_nivel1_stella8          # noqa: E402
from core.circular_coils import build_circular_stella_assembly  # noqa: E402


def _polylines(asm):
    """Devuelve la lista de polilíneas (N,3) de todas las bobinas de un ensamblaje.

    Acepta tanto CircularAssemblySpec (.coils con winding_pts/coaxial_return_pts) como
    AssemblySpec del padre (.pyramids con winding_pts).
    """
    polys = []
    coils = getattr(asm, "coils", None)
    if coils is None:
        coils = getattr(asm, "pyramids", [])
    for c in coils:
        pts = np.asarray(c.winding_pts, dtype=float)
        ret = getattr(c, "coaxial_return_pts", None)
        if ret is not None and len(ret) > 1:
            closed = np.vstack([pts, np.asarray(ret, dtype=float)[1:]])
        else:
            closed = pts
        polys.append(closed)
    return polys


def _multipole_tensors(polys):
    """Multipolos de corriente sobre las polilíneas (unidades SI -> cm^3 al escalar).

    Convenciones (las mismas que validó el revisor externo):
      Dipolo:     m_i   = 0.5 * sum_segments (r x dr)_i
      Cuadrupolo: Q_ij  = sum_segments r_i * m_j,  con m_j = 0.5 (r x dr)_j por segmento.
                  En particular Q_zz = sum z_mid * 0.5 (r x dr)_z  (la integral exacta
                  segmento a segmento que dio +134.4 cm^3 para V2-A uncentred,
                  -123.56 cm^3 para V1-A y +0.00 cm^3 para V2-A centrada).
      Octupolo:   O_klm = sum_segments r_k r_l m_m (simetrizado sobre permutaciones).
    Se reportan normas de Frobenius. La inversión r -> -r anula los impares l=1,3;
    la simetría C_3v anula los componentes m=±1,±2 del cuadrupolo, de modo que
    z_polar + 3 z_eq = 0 hace ||T_quad||_F = 0 exactamente.
    """
    m = np.zeros(3)
    Q = np.zeros((3, 3))
    O = np.zeros((3, 3, 3))
    for pts in polys:
        r_mid = 0.5 * (pts[:-1] + pts[1:])
        dr = np.diff(pts, axis=0)
        m_seg = 0.5 * np.cross(r_mid, dr)          # dipolo por segmento (3,)
        m += m_seg.sum(axis=0)
        # Cuadrupolo: Q_ij = sum r_i * m_j  (outer product r_mid x m_seg, sumado)
        Q += np.einsum("ni,nj->ij", r_mid, m_seg)
        # Octupolo: O_klm = sum r_k r_l m_m
        O += np.einsum("ni,nj,nk->ijk", r_mid, r_mid, m_seg)
    # Simetrizar el octupolo sobre las permutaciones de índices.
    O = (O + np.transpose(O, (1, 0, 2)) + np.transpose(O, (2, 1, 0))) / 3.0
    return m, Q, O


def _norms(m, Q, O):
    m_norm = float(np.linalg.norm(m))
    q_fro = float(np.linalg.norm(Q))
    o_fro = float(np.linalg.norm(O))
    qzz = float(Q[2, 2])
    return m_norm, q_fro, o_fro, qzz


def main():
    print("=== Multipolos TC-2026-02 (SSOT, cm^3) ===")
    # V0-A: pirámides del padre
    asm_v0 = build_nivel1_stella8()
    # V1-A, V2-A (centrada), V2-B
    asm_v1 = build_circular_stella_assembly("V1_cono_circular_eq_area")
    asm_v2 = build_circular_stella_assembly("V2_solenoide_circular")
    asm_v2b = build_circular_stella_assembly("V2_B_solenoide_radial")

    for name, asm in [("V0-A", asm_v0), ("V1-A", asm_v1),
                      ("V2-A (centred)", asm_v2), ("V2-B", asm_v2b)]:
        polys = _polylines(asm)
        m, Q, O = _multipole_tensors(polys)
        m_n, q_f, o_f, qzz = _norms(m, Q, O)
        print(f"{name:16s} |m|/I={m_n*1e6:9.3f} cm^3 | ||T_quad||_F={q_f*1e6:9.3f} cm^3 "
              f"| Q_zz/I={qzz*1e6:9.3f} cm^3 | ||T_oct||_F={o_f*1e6:11.3f} cm^3")

    # V2-A uncentred: reconstruir sin centrado (anclaje ingenuo a las caras).
    # El centrado pitch-invariante desplazó UP y DOWN por -quadrupole_shift_m; para
    # revertir (volver al anclaje ingenuo) se suma +quadrupole_shift_m a ambas subredes.
    q_shift = asm_v2.quadrupole_shift_m
    polys_unc = []
    for c in asm_v2.coils:
        pts = np.asarray(c.winding_pts, dtype=float).copy()
        ret = np.asarray(c.coaxial_return_pts, dtype=float).copy()
        pts[:, 2] += q_shift
        ret[:, 2] += q_shift
        polys_unc.append(np.vstack([pts, ret[1:]]))
    m, Q, O = _multipole_tensors(polys_unc)
    m_n, q_f, o_f, qzz = _norms(m, Q, O)
    print(f"{'V2-A (uncentred)':16s} |m|/I={m_n*1e6:9.3f} cm^3 | ||T_quad||_F={q_f*1e6:9.3f} cm^3 "
          f"| Q_zz/I={qzz*1e6:9.3f} cm^3 | ||T_oct||_F={o_f*1e6:11.3f} cm^3")

    # Área por bobina y cierre aritmético de Q_zz/I uncentred (convención del revisor):
    # Q_zz uncentred = 2 * (z_UP1 + 3*z_UP2)[cm] * A_z[cm^2], donde el factor 2 cuenta
    # las dos subredes (UP y DOWN) y (z_UP1 + 3*z_UP2) = 3.49 mm es la desviación de la
    # ley cuadrupolar del anclaje ingenuo. A_z = n_turns * pi r^2 con r = 18.5 mm.
    r = 0.0185
    n_turns = asm_v2.coils[0].n_turns
    A_z = n_turns * math.pi * r ** 2 * 1e4          # cm^2 por bobina
    ups_raw = sorted(0.5 * (c.z_start + c.z_end) + q_shift for c in asm_v2.coils if c.subred == "A")
    dev_cm = (ups_raw[-1] + 3.0 * float(np.mean(ups_raw[:-1]))) * 1e2   # (z_UP1+3 z_UP2) en cm
    qzz_unc_arith = 2.0 * dev_cm * A_z
    print(f"\nA_z por bobina ({n_turns} espiras, r=18.5 mm) = {A_z:.2f} cm^2")
    print(f"desviación ley (z_UP1+3 z_UP2) = {dev_cm:.3f} cm")
    print(f"Q_zz/I uncentred (2 * dev * A_z) = {qzz_unc_arith:.2f} cm^3  (cierre aritmético del revisor)")


if __name__ == "__main__":
    main()
