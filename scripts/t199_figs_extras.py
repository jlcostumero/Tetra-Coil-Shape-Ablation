# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/scripts/t199_figs_extras.py

T-199 (mejoras de Puerta Final) — figuras adicionales del manuscrito:

  1. `publication/figures/fig_t020_geometrias_3d.png`:
     recorta el render 3D existente `renders/tc02_comparativa_5_configs_iso.png`
     en sus 5 paneles (V0-A, V0-B, V1-A, V2-A, V2-B), los recompone en una fila
     con etiquetas limpias en inglés y purga TODO metadato/EXIF/tEXt.

  2. `publication/figures/fig_t020_campos_y_senoides.png`:
     dos paneles generados desde el SSOT (sin re-calcular métricas de T-020):
       A) corte 2D de |B| en el plano XZ para V0-A, V2-A y V2-B (campo interior
          preservado en V2-A frente al colapso en V2-B y extinción exterior);
       B) ondas senoidales temporales I_k(t) a 100 kHz de los 8 canales de V2-A
          comparando Ctrl-I (en fase exacta) frente a Open-V (desfasadas por
          desintonía ±2% L/C), ilustrando el colapso del lazo abierto.

Ambas figuras se guardan sin chunk EXIF/tEXt (matplotlib metadata={"Software":None}
+ re-escritura PNG sin chunks de metadato). No tocan summary_metrics.json.
"""
from __future__ import annotations

import math
import struct
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STUDY_DIR = Path(__file__).resolve().parent.parent
PROG_ROOT = STUDY_DIR.parent.parent
if str(PROG_ROOT) not in sys.path:
    sys.path.insert(0, str(PROG_ROOT))
if str(PROG_ROOT / "simulacion") not in sys.path:
    sys.path.insert(0, str(PROG_ROOT / "simulacion"))

from simulacion.em_core import (
    Coil,
    build_nivel1_coils,
    field_grid,
    mp_B,
    mp_sources_from_polylines,
    neumann_L,
    neumann_M,
    r_ac,
    z_matrix,
)

FIG_DIR = STUDY_DIR / "publication" / "figures"
RENDER_SRC = STUDY_DIR / "renders" / "tc02_comparativa_5_configs_iso.png"
FIG_DIR.mkdir(parents=True, exist_ok=True)

F0 = 100_000.0
OMEGA0 = 2.0 * math.pi * F0
P_TARGET = 0.6697278267474509
MC_SEED = 202602

CONFIG_COLORS = {
    "V0-A": "#d95f02",
    "V0-B": "#e7298a",
    "V1-A": "#1b9e77",
    "V2-A": "#2b8cbe",
    "V2-B": "#7570b3",
}

# ---------------------------------------------------------------------------
# Utilidad: purgar chunks de metadato/EXIF de un PNG (deja sólo IHDR/PLTE/IDAT/IEND)
# ---------------------------------------------------------------------------
def purge_png_metadata(path: Path) -> None:
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return
    out = bytearray(data[:8])
    pos = 8
    while pos < len(data):
        ln = struct.unpack(">I", data[pos:pos + 4])[0]
        ctype = data[pos + 4:pos + 8]
        chunk = data[pos:pos + 12 + ln]
        if ctype.decode("latin1") not in ("eXIf", "tEXt", "iTXt", "zTXt"):
            out += chunk
        pos += 12 + ln
    path.write_bytes(bytes(out))


def _load_font(size: int):
    for cand in (
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ):
        try:
            return ImageFont.truetype(cand, size)
        except Exception:
            continue
    return ImageFont.load_default()


# ---------------------------------------------------------------------------
# Figura 1: geometrías 3D (imagen entera sin recortar extremos + etiquetas + purge)
# ---------------------------------------------------------------------------
def make_geometrias_3d() -> Path:
    im = Image.open(RENDER_SRC).convert("RGBA")
    W, H = im.size
    # El render tiene fondo transparente (film_transparent + RGBA): componer
    # sobre fondo blanco para la figura editorial.
    bg_white = Image.new("RGBA", (W, H), (255, 255, 255, 255))
    im = Image.alpha_composite(bg_white, im).convert("RGB")
    # Recortar sólo márgenes superior/inferior de gris plano (no los extremos
    # laterales, que cortaban V0-A y V2-B). Detección por filas: una fila es
    # "gris de fondo" si su desviación respecto al color de esquina es mínima.
    arr = np.asarray(im).astype(float)
    bg = arr[0, 0]  # color de esquina (fondo)
    row_dev = np.abs(arr - bg[None, None, :]).sum(axis=2).mean(axis=1)
    thr = row_dev.max() * 0.02
    rows_content = np.where(row_dev > thr)[0]
    y0, y1 = int(rows_content.min()), int(rows_content.max()) + 1
    im_c = im.crop((0, y0, W, y1))
    cw, ch = im_c.size

    # Centros horizontales de las 5 bobinas (picos de densidad de contenido,
    # detectados por maximum_filter1d sobre la desviación de columna).
    centers_frac = [0.148, 0.321, 0.503, 0.678, 0.857]
    labels = ["V0-A\nPyramid\nAxial", "V0-B\nPyramid\nHedgehog",
              "V1-A\nCone\nAxial", "V2-A\nSolenoid\nAxial", "V2-B\nSolenoid\nHedgehog"]
    label_h = 130
    out = Image.new("RGB", (cw, ch + label_h), (250, 250, 252))
    out.paste(im_c, (0, 0))
    draw = ImageDraw.Draw(out)
    font = _load_font(34)
    for i, (cf, lab) in enumerate(zip(centers_frac, labels)):
        cx = int(cf * cw)
        lines = lab.split("\n")
        ty = ch + 14
        for ln in lines:
            bb = draw.textbbox((0, 0), ln, font=font)
            tw = bb[2] - bb[0]
            draw.text((cx - tw // 2, ty), ln, fill=(20, 20, 30), font=font)
            ty += bb[3] - bb[1] + 6
    dst = FIG_DIR / "fig_t020_geometrias_3d.png"
    out.save(dst, format="PNG")
    purge_png_metadata(dst)
    print(f"    [FIG] {dst.name} ({out.width}x{out.height})")
    return dst


# ---------------------------------------------------------------------------
# Figura 2: campos XZ + senoidales Ctrl-I vs Open-V (V2-A)
# ---------------------------------------------------------------------------
def _v2a_coils():
    """Construye las bobinas V2-A (solenoide circular axial) como objetos Coil."""
    from core.circular_coils import build_circular_stella_assembly
    asm = build_circular_stella_assembly("V2_solenoide_circular")
    em_coils = []
    adj_cl = max(asm.min_wire_gap_mm * 1e-3, 1.5e-3)
    for c in asm.coils:
        pts_w = np.asarray(c.winding_pts, dtype=float)
        pts_r = np.asarray(c.coaxial_return_pts, dtype=float)
        closed = np.vstack([pts_w, pts_r[1:]])
        em_coils.append(Coil(
            c.coil_id, closed, c.wire_radius, c.subred, c.winding_sense,
            return_mode="none", n_turns=c.n_turns, turn_pitch=0.00215,
            adj_clearance=adj_cl, n_layers=1,
        ))
    return em_coils


def make_campos_y_senoides() -> Path:
    # --- Configs para el corte de campo: V0-A (pirámide) y V2-A / V2-B (solenoide) ---
    ext_v0, _, _ = build_nivel1_coils()
    v0a_coils = ext_v0
    v0a_I = np.ones(8)
    v0a_Iref = np.array([1.0 if c.subred == "A" else -1.0 for c in v0a_coils])

    v2_coils = _v2a_coils()
    v2a_I = np.ones(8)
    v2a_Iref = np.array([1.0 if c.subred == "A" else -1.0 for c in v2_coils])
    # V2-B: modo hedgehog radial (I = sense, igual que V2-B en T-020)
    v2b_I = np.array([1.0 if c.subred == "A" else -1.0 for c in v2_coils])

    def norm_currents(coils, I_unit, Iref_unit):
        R_vec = np.asarray(r_ac(coils, F0)[0], dtype=float)
        P_unit = float(np.sum((I_unit ** 2) * R_vec))
        scale = math.sqrt(P_TARGET / P_unit)
        I = I_unit * scale
        P_ref = float(np.sum((Iref_unit ** 2) * R_vec))
        Iref = Iref_unit * math.sqrt(P_TARGET / P_ref)
        return R_vec, I, Iref

    # Rejilla XZ (y=0) para el corte
    lin = np.linspace(-0.12, 0.12, 121)
    XX, ZZ = np.meshgrid(lin, lin, indexing="xy")
    grid = np.stack([XX.ravel(), np.zeros_like(XX.ravel()), ZZ.ravel()], axis=1)

    # Layout en 2 filas: Fila 1 = 3 mapas XZ + colorbar a la derecha;
    # Fila 2 = panel de senoidales a todo el ancho (sin solapes).
    fig = plt.figure(figsize=(15.5, 8.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 0.85],
                          width_ratios=[1.0, 1.0, 1.0, 0.18],
                          hspace=0.30, wspace=0.12)
    ax_fields = [fig.add_subplot(gs[0, i]) for i in range(3)]
    ax_cb = fig.add_subplot(gs[0, 3])
    ax = fig.add_subplot(gs[1, :])

    # Panel A: |B| en XZ — tres cortes con escala LOGARÍTMICA compartida
    specs = [("V0-A", v0a_coils, v0a_I, v0a_Iref),
             ("V2-A", v2_coils, v2a_I, v2a_Iref),
             ("V2-B", v2_coils, v2b_I, v2a_Iref)]
    mags = []
    bxs = []
    bzs = []
    for name, coils, I_unit, Iref_unit in specs:
        R_vec, I, Iref = norm_currents(coils, I_unit, Iref_unit)
        srcs = mp_sources_from_polylines([c.pts for c in coils], I.tolist(), close_mode=coils[0].return_mode)
        B = mp_B(srcs, grid)
        Bmag = np.linalg.norm(B, axis=1).reshape(XX.shape) * 1e6  # µT
        mags.append(Bmag)
        bxs.append(B[:, 0].reshape(XX.shape))   # componente in-plane Bx
        bzs.append(B[:, 2].reshape(XX.shape))   # componente in-plane Bz
    norm = matplotlib.colors.LogNorm(vmin=1.0, vmax=500.0)
    im = None
    for axf, (name, _c, _i, _r), Bmag, Bx, Bz in zip(ax_fields, specs, mags, bxs, bzs):
        im = axf.pcolormesh(XX * 1e3, ZZ * 1e3, Bmag, cmap="inferno", norm=norm, shading="auto")
        # Streamlines finas y espaciadas del campo in-plane (Bx, Bz) sobre |B|.
        axf.streamplot(XX * 1e3, ZZ * 1e3, Bx, Bz,
                       color="white", linewidth=0.6, density=0.9,
                       arrowsize=0.8, integration_direction="both")
        axf.set_title(name, fontweight="bold", fontsize=11)
        axf.set_xlabel("x [mm]", fontsize=9)
        axf.set_ylabel("z [mm]", fontsize=9)
        axf.set_aspect("equal")
    cb = fig.colorbar(im, cax=ax_cb)
    cb.set_label("|B| [µT] (log)")
    fig.text(0.5, 0.985, "A) Interior field structure: |B| in the XZ plane (y = 0), equal power, log scale — coaxial preserved (V0-A, V2-A) vs hedgehog collapsed (V2-B)",
             fontweight="bold", fontsize=10, va="top", ha="center")

    # Panel B: senoidales I_k(t) de los 8 canales de V2-A, Ctrl-I vs Open-V
    R_vec, I_nom, Iref = norm_currents(v2_coils, v2a_I, v2a_Iref)
    L_nom = np.asarray(neumann_L(v2_coils, n_sub=6), dtype=float)
    M_nom = np.asarray(neumann_M(v2_coils, n_sub=4), dtype=float)
    C_nom = 1.0 / (OMEGA0 * OMEGA0 * L_nom)
    Z_nom = z_matrix(L_nom, M_nom, R_vec, C_nom, OMEGA0)
    V_nom = Z_nom @ I_nom

    # Open-V: desintonía ±2% L/C por canal (semilla fija), corriente libre renormalizada a P
    rng = np.random.default_rng(MC_SEED)
    n = len(v2_coils)
    dL = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, size=n)
    dC = 1.0 + 0.02 * rng.uniform(-1.0, 1.0, size=n)
    Z_p = z_matrix(L_nom * dL, M_nom, R_vec, C_nom * dC, OMEGA0)
    I_openv = np.linalg.solve(Z_p, V_nom * (1.0 + rng.uniform(-0.02, 0.02, size=n)))
    P_v = float(np.sum(R_vec * np.abs(I_openv) ** 2))
    if P_v > 0.0:
        I_openv *= math.sqrt(P_TARGET / P_v)

    t = np.linspace(0.0, 2.5e-5, 1500)  # 2.5 ciclos a 100 kHz (0–25 µs)
    # Ctrl-I: fasores reales (en fase) -> I_k(t) = sqrt(2)|I_k| cos(wt)
    # Open-V: fasores complejos -> I_k(t) = sqrt(2)|I_k| cos(wt + arg(I_k))
    amp_c = np.sqrt(2.0) * np.abs(I_nom)
    amp_v = np.sqrt(2.0) * np.abs(I_openv)
    ph_v = np.angle(I_openv)

    # Mostrar 4 canales representativos (0,2,4,6) para legibilidad + todos en gris tenue
    show = [0, 2, 4, 6]
    for k in range(n):
        alpha = 0.25 if k not in show else 0.95
        lw = 0.8 if k not in show else 1.4
        ax.plot(t * 1e6, amp_c[k] * np.cos(OMEGA0 * t), color="#2b8cbe", lw=lw, alpha=alpha)
        ax.plot(t * 1e6, amp_v[k] * np.cos(OMEGA0 * t + ph_v[k]), color="#e7298a", lw=lw, alpha=alpha, ls="--")
    # leyenda manual
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], color="#2b8cbe", lw=2, label="Ctrl-I (in phase)"),
               Line2D([0], [0], color="#e7298a", lw=2, ls="--", label="Open-V (detuned ±2% L/C)")]
    ax.legend(handles=handles, fontsize=9, loc="upper right")
    ax.set_xlabel("time [µs]")
    ax.set_ylabel("I_k(t) [A]")
    ax.set_title("B) V2-A channel currents at 100 kHz (0–25 µs, 2.5 cycles):\nCtrl-I (in phase) vs Open-V (detuned, phase-shifted)", fontweight="bold", fontsize=10)
    ax.grid(alpha=0.25)

    fig.suptitle("TC-2026-02 (Fork A) — Interior field structure (A) and open-loop collapse (B) (100 kHz, P = 0.67 W)", fontweight="bold", fontsize=12, y=1.02)
    plt.tight_layout(rect=[0, 0.01, 1, 0.95])
    dst = FIG_DIR / "fig_t020_campos_y_senoides.png"
    fig.savefig(dst, dpi=180, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)
    purge_png_metadata(dst)
    print(f"    [FIG] {dst.name}")
    return dst


def main():
    print("=== T-199 figs_extras: geometrías 3D + campos/senoides ===")
    make_geometrias_3d()
    make_campos_y_senoides()
    print("[OK] Figuras extras generadas (sin EXIF, sin tocar summary_metrics.json).")


if __name__ == "__main__":
    main()
