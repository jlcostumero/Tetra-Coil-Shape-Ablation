# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/scripts/t199_planos_ortogonales.py

Genera `publication/figures/fig_t020_planos_ortogonales.{pdf,png}` comparando
lado a lado V0-A (Pyramid), V1-A (Cone) y V2-A (Solenoid) en 2 filas
(XY arriba, XZ abajo) con cotas limpias en inglés, usando la plantilla
reutilizable `engine/ortho_blueprint.py` (estilo plano técnico de TC-2026-01).

Cotas: radio inscrito de cavidad r_in = 40.82 mm, dimensiones de bobina
(r = 18.50 mm, h = 36.55 mm, paso 2.15 mm en V2-A) y holguras mínimas
(1.76 mm vs 5.39 mm vs 19.50 mm).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

STUDY_DIR = Path(__file__).resolve().parent.parent
PROG_ROOT = STUDY_DIR.parent.parent
if str(PROG_ROOT) not in sys.path:
    sys.path.insert(0, str(PROG_ROOT))
if str(PROG_ROOT / "simulacion") not in sys.path:
    sys.path.insert(0, str(PROG_ROOT / "simulacion"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from core.geometry_core import build_nivel1_stella8
from core.circular_coils import build_circular_stella_assembly
from engine.ortho_blueprint import (
    COL_DN, COL_UP, default_legend, draw_orthographic_blueprints,
)

FIG_DIR = STUDY_DIR / "publication" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

R_IN_MM = 40.82
GAP_V0A = 1.76
GAP_V1A = 5.39
# GAP_V2A se lee dinámicamente del SSOT (posiciones centradas de V2-A): 19.50 mm.
GAP_V2A = round(build_circular_stella_assembly("V2_solenoide_circular").min_wire_gap_mm, 2)
R_COIL_MM = 18.50
H_COIL_MM = 36.55
PITCH_MM = 2.15


def _v0a_coils():
    asm = build_nivel1_stella8()
    return asm.pyramids, asm.octahedra[0]


def _circular_coils(variant):
    asm = build_circular_stella_assembly(variant)
    return asm.coils, None


def main():
    v0_coils, v0_oct = _v0a_coils()
    v1_coils, _ = _circular_coils("V1_cono_circular_eq_area")
    v2_coils, _ = _circular_coils("V2_solenoide_circular")

    # Cotas por configuración (cajas de texto + flechas de holgura).
    def dims_v0(ax):
        ax.add_patch(plt.Circle((0, 0), R_IN_MM, fill=False, edgecolor=COL_UP, ls=":", lw=1.2))
        ax.annotate(f"Free cavity r_in = {R_IN_MM} mm", xy=(29, 29), xytext=(38, 84),
                    fontsize=7.3, color="#7a2c00",
                    arrowprops=dict(arrowstyle="->", color="#7a2c00", lw=0.9))
        ax.text(-118, 96, f"V0-A Pyramid\nMin. gap = {GAP_V0A} mm",
                fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#aaaaaa", alpha=0.9))

    def dims_v1(ax):
        ax.add_patch(plt.Circle((0, 0), R_IN_MM, fill=False, edgecolor=COL_UP, ls=":", lw=1.2))
        ax.text(-118, 96, f"V1-A Cone\nMin. gap = {GAP_V1A} mm",
                fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#aaaaaa", alpha=0.9))

    def dims_v2(ax):
        ax.add_patch(plt.Circle((0, 0), R_IN_MM, fill=False, edgecolor=COL_UP, ls=":", lw=1.2))
        ax.text(-118, 96, f"V2-A Solenoid\nr = {R_COIL_MM} mm, h = {H_COIL_MM} mm\npitch = {PITCH_MM} mm\nMin. gap = {GAP_V2A} mm",
                fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#aaaaaa", alpha=0.9))

    # Fila 1: XY de las 3 configs en un solo eje (superpuestas con desplazamiento X).
    # Fila 2: XZ de las 3 configs.
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 10.0))
    plt.rcParams.update({"font.size": 8.5, "axes.grid": True, "grid.alpha": 0.2})

    configs = [
        ("V0-A Pyramid", v0_coils, v0_oct, dims_v0),
        ("V1-A Cone", v1_coils, None, dims_v1),
        ("V2-A Solenoid", v2_coils, None, dims_v2),
    ]
    for col, (name, coils, octs, dims_fn) in enumerate(configs):
        ax_xy = axes[0, col]
        ax_xz = axes[1, col]
        for ax, view, vtitle, xl, yl in [
            (ax_xy, "xy", "Planta XY", "X [mm]", "Y [mm]"),
            (ax_xz, "xz", "Alzado XZ", "X [mm]", "Z [mm]"),
        ]:
            if octs is not None:
                from engine.ortho_blueprint import _draw_octahedron_edges
                pfn = (lambda p: ((np.asarray(p) * 1e3)[:, 0], (np.asarray(p) * 1e3)[:, 1])) if view == "xy" \
                    else (lambda p: ((np.asarray(p) * 1e3)[:, 0], (np.asarray(p) * 1e3)[:, 2]))
                _draw_octahedron_edges(ax, octs, pfn, color="#333333", lw=1.1, ls="--", alpha=0.65)
            for c in coils:
                col_c = COL_UP if getattr(c, "subred", "A") == "A" else COL_DN
                pts = np.asarray(c.winding_pts, dtype=float) * 1e3
                if view == "xy":
                    u, v = pts[:, 0], pts[:, 1]
                else:
                    u, v = pts[:, 0], pts[:, 2]
                ax.plot(u, v, color=col_c, lw=0.75, alpha=0.88, zorder=3)
            ax.set_aspect("equal")
            ax.set_xlabel(xl); ax.set_ylabel(yl)
            ax.set_xlim(-125, 125); ax.set_ylim(-125, 125)
        axes[0, col].set_title(f"{name} — Top View (XY)", fontweight="bold")
        axes[1, col].set_title(f"{name} — Front Elevation (XZ)", fontweight="bold")
        dims_fn(axes[0, col])

    fig.suptitle("TC-2026-02 (Fork A) — Dimensioned Orthographic Blueprints: V0-A Pyramid vs V1-A Cone vs V2-A Solenoid (SSOT)",
                 fontsize=11.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])

    out_pdf = FIG_DIR / "fig_t020_planos_ortogonales.pdf"
    out_png = FIG_DIR / "fig_t020_planos_ortogonales.png"
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=180, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)
    from engine.ortho_blueprint import _purge_png_metadata
    _purge_png_metadata(out_png)
    print(f"[OK] {out_pdf.name} + {out_png.name} generados.")


if __name__ == "__main__":
    main()
