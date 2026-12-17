# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/tests/test_circular_coils.py
Tests deterministas del SSOT aditivo `core/circular_coils.py` (TC-2026-02).
Verifica:
  1. Paridad exacta 4 UP (+Z, CCW) + 4 DOWN (-Z, CW).
  2. Simetría C3v (rotación 120° en Z + espejo x->-x; sin espejo y->-y).
  3. Cero colisiones y holgura mínima positiva superficie-a-superficie entre bobinas.
  4. Cavidad libre central (r < 35 mm sin invasión de hilo).
  5. Reducción esperada de longitud/masa de cobre en V1 respecto a V0 (círculo vs triángulo igual área).
"""
import math
import sys
from pathlib import Path
import numpy as np

# Detección agnóstica de la raíz: sube hasta encontrar el paquete `core/`.
# Funciona tanto en el layout del estudio (studies/<ID>/tests/) como en el
# paquete de release descomprimido (tests/ en la raíz).
ROOT = Path(__file__).resolve().parent
while ROOT != ROOT.parent and not (ROOT / "core").is_dir():
    ROOT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from core.geometry_core import build_nivel1_stella8
from core.circular_coils import build_circular_stella_assembly


def test_variant(variant: str, min_expected_gap_mm: float):
    asm = build_circular_stella_assembly(variant)
    assert len(asm.coils) == 8, f"Esperadas 8 bobinas, encontradas {len(asm.coils)}"
    n_up = sum(1 for c in asm.coils if c.subred == "A" and c.winding_sense == +1)
    n_dn = sum(1 for c in asm.coils if c.subred == "B" and c.winding_sense == -1)
    assert n_up == 4 and n_dn == 4, f"Paridad rota: UP={n_up}, DN={n_dn}"

    # Cero colisiones y holgura mínima
    assert asm.min_wire_gap_mm >= min_expected_gap_mm, (
        f"{variant}: holgura {asm.min_wire_gap_mm:.2f} mm < {min_expected_gap_mm:.2f} mm"
    )

    # Cavidad libre central r < 35 mm (ningún hilo invade r < 35 mm)
    min_r_mm = min(
        float(np.min(np.linalg.norm(np.asarray(c.winding_pts), axis=1))) * 1e3
        for c in asm.coils
    )
    assert min_r_mm > 35.0 + asm.wire_radius * 1e3, (
        f"{variant}: hilo invade cavidad libre r<35 mm (min_r={min_r_mm:.2f} mm)"
    )

    # Simetría C3v sobre los centros de base (tolerancia 0.1 mm)
    cen = np.array([c.base_center for c in asm.coils]) * 1e3
    t = 2.0 * math.pi / 3.0
    rz = np.array([[math.cos(t), -math.sin(t), 0.0], [math.sin(t), math.cos(t), 0.0], [0.0, 0.0, 1.0]])

    def inv(m):
        return all(min(np.linalg.norm(a - b) for b in cen) < 0.1 for a in m)

    assert inv(cen @ rz.T), f"{variant}: falla simetría C3 en Z"
    assert inv(cen * np.array([-1.0, 1.0, 1.0])), f"{variant}: falla espejo x->-x"
    assert not inv(cen * np.array([1.0, -1.0, 1.0])), f"{variant}: espejo y->-y inesperado"

    # Retorno coaxial central presente (4 puntos exactos cerrando la espira)
    for c in asm.coils:
        assert len(c.coaxial_return_pts) == 4
        assert np.allclose(c.coaxial_return_pts[0], c.winding_pts[-1])
        assert np.allclose(c.coaxial_return_pts[-1], c.winding_pts[0])

    print(
        f"[PASS] {variant}: 4 UP + 4 DOWN | L_total={asm.total_wire_length_m:.3f} m | "
        f"Cu={asm.total_copper_mass_g:.1f} g | holgura_min={asm.min_wire_gap_mm:.2f} mm | "
        f"r_min_cav={min_r_mm:.2f} mm | C3v OK"
    )
    return asm


def main():
    v0 = build_nivel1_stella8()
    v0_len = sum(
        float(np.sum(np.linalg.norm(np.diff(np.asarray(p.winding_pts), axis=0), axis=1)))
        for p in v0.pyramids
    )
    v1 = test_variant("V1_cono_circular_eq_area", min_expected_gap_mm=3.0)
    v2a = test_variant("V2_solenoide_circular", min_expected_gap_mm=5.0)
    v2b = test_variant("V2_B_solenoide_radial", min_expected_gap_mm=5.0)
    assert abs(v2a.total_copper_mass_g - v2b.total_copper_mass_g) < 0.5, "V2-A y V2-B deben tener igual masa de cobre"

    # Círculo de igual área debe reducir la longitud de hilo en ~15-25% respecto a triángulo V0
    saving_pct = (1.0 - v1.total_wire_length_m / v0_len) * 100.0
    assert 12.0 <= saving_pct <= 28.0, f"Ahorro de cobre inesperado en V1: {saving_pct:.2f}%"
    print(f"[PASS] Ahorro geométrico de cobre V1 vs V0 (misma área de espira): -{saving_pct:.2f}% ({v1.total_wire_length_m:.2f} m vs {v0_len:.2f} m)")

    # V2-A centrada cuadrupolarmente: ley analítica z_polar + 3*z_eq = 0 (Q_zz = 0),
    # pitch-invariante (el centrado se recalcula a partir de los centros reales).
    ups = sorted(0.5 * (c.z_start + c.z_end) for c in v2a.coils if c.subred == "A")
    z_polar, z_eq = ups[-1], float(np.mean(ups[:-1]))
    law_mm = (z_polar + 3.0 * z_eq) * 1e3
    assert abs(law_mm) < 0.01, f"V2-A: ley cuadrupolar rota z_polar+3*z_eq = {law_mm:.4f} mm"
    # Pitch-invariante: el centrado debe cumplirse también a pitch 3.50 mm.
    v2a_wide = build_circular_stella_assembly("V2_solenoide_circular", pitch_override_m=3.50e-3)
    ups_w = sorted(0.5 * (c.z_start + c.z_end) for c in v2a_wide.coils if c.subred == "A")
    law_w = (ups_w[-1] + 3.0 * float(np.mean(ups_w[:-1]))) * 1e3
    assert abs(law_w) < 0.01, f"V2-A pitch 3.50 mm: ley cuadrupolar rota z_polar+3*z_eq = {law_w:.4f} mm"
    print(f"[PASS] V2-A quadrupole-centered: ley z_polar+3*z_eq = {law_mm:.4f} mm ~ 0 (Q_zz=0), pitch-invariante (3.50 mm: {law_w:.4f} mm) | Cu={v2a.total_copper_mass_g:.1f} g")
    print("=== TODOS LOS TESTS GEOMÉTRICOS TC-2026-02 (CIRCULAR COILS): PASS ===")


if __name__ == "__main__":
    main()
