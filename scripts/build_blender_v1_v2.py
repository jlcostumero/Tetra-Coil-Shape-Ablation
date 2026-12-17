# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/scripts/build_blender_v1_v2.py

Genera las escenas CAD/PBR 3D editables (.blend) y los renders de validación visual
para Puerta Humana 1 (T-000) de TC-2026-02 (Fork A — Ablación de Forma),
consumiendo EXCLUSIVAMENTE `core/geometry_core.py` y `core/circular_coils.py` (SSOT).

Salidas en `studies/TC-2026-02_ablacion_forma/renders/`:
  - tc02_V1_cono_circular.blend + tc02_V1_cono_circular_iso.png
  - tc02_V2_solenoide_circular.blend + tc02_V2_solenoide_circular_iso.png
  - tc02_comparativa_V0_V1_V2.blend + tc02_comparativa_V0_V1_V2_iso.png + tc02_comparativa_V0_V1_V2_plantaXY.png

Uso:
  /snap/blender/current/blender --background --python studies/TC-2026-02_ablacion_forma/scripts/build_blender_v1_v2.py
"""

import math
import os
import sys
import bpy
from mathutils import Vector

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
STUDY_DIR = os.path.dirname(SCRIPT_DIR)
PROJ_ROOT = os.path.dirname(os.path.dirname(STUDY_DIR))
if PROJ_ROOT not in sys.path:
    sys.path.insert(0, PROJ_ROOT)

from core.geometry_core import (
    PyramidCoilSpec,
    _populate_pyramid_geometry,
    build_nivel1_stella8,
    rot_to_vertical,
    v_add,
    v_cross,
    v_dot,
    v_scale,
    v_sub,
    v_unit,
)
from core.circular_coils import build_circular_stella_assembly

RENDERS_DIR = os.path.join(STUDY_DIR, "renders")
os.makedirs(RENDERS_DIR, exist_ok=True)


def reset_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = 48
    scene.cycles.use_denoising = True
    scene.cycles.denoising_input_passes = "RGB_ALBEDO_NORMAL"
    scene.render.resolution_x = 1440
    scene.render.resolution_y = 900
    scene.render.image_settings.file_format = "PNG"
    # Fondo claro de estudio técnico
    world = bpy.data.worlds.new("StudioWorld")
    scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes.get("Background")
    if bg:
        bg.inputs[0].default_value = (0.94, 0.95, 0.97, 1.0)
        bg.inputs[1].default_value = 0.85
    return scene


def make_mat(name, rgba, metallic=0.85, roughness=0.28):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    if bsdf:
        bsdf.inputs["Base Color"].default_value = rgba
        bsdf.inputs["Metallic"].default_value = metallic
        bsdf.inputs["Roughness"].default_value = roughness
    return mat


def get_col(name):
    if name in bpy.data.collections:
        return bpy.data.collections[name]
    col = bpy.data.collections.new(name)
    bpy.context.scene.collection.children.link(col)
    return col


def add_poly_curve(name, pts, radius, mat, col, offset=(0.0, 0.0, 0.0), bevel_res=4):
    cdata = bpy.data.curves.new(name=name, type="CURVE")
    cdata.dimensions = "3D"
    cdata.bevel_depth = radius
    cdata.bevel_resolution = bevel_res
    cdata.use_fill_caps = True
    sp = cdata.splines.new("POLY")
    sp.points.add(len(pts) - 1)
    ox, oy, oz = offset
    for i, (x, y, z) in enumerate(pts):
        sp.points[i].co = (x + ox, y + oy, z + oz, 1.0)
    obj = bpy.data.objects.new(name, cdata)
    obj.data.materials.append(mat)
    col.objects.link(obj)
    return obj


def add_octahedron_frame(oct_spec, mat_frame, col, offset=(0.0, 0.0, 0.0)):
    verts = oct_spec.vertices
    # 12 aristas del octaedro regular (distancia igual a lattice_edge_a)
    a = oct_spec.lattice_edge_a
    n = len(verts)
    for i in range(n):
        for j in range(i + 1, n):
            d = math.dist(verts[i], verts[j])
            if abs(d - a) < 0.015:
                add_poly_curve(
                    f"OctEdge_{i}_{j}", [verts[i], verts[j]], 0.0012, mat_frame, col, offset=offset, bevel_res=3
                )


def build_v0_in_scene(mats, offset=(0.0, 0.0, 0.0), prefix="V0"):
    asm = build_nivel1_stella8()
    col = get_col(f"{prefix}_Piramides")
    add_octahedron_frame(asm.octahedra[0], mats["frame"], col, offset=offset)
    for p in asm.pyramids:
        m = mats["up"] if p.subred == "A" else mats["dn"]
        add_poly_curve(f"{prefix}_{p.coil_id}", p.winding_pts, p.wire_radius, m, col, offset=offset)
        # Retorno coaxial central (eje vertical desde apex a base)
        pts = p.winding_pts
        cx, cy = p.base_center[0], p.base_center[1]
        z_end, z_start = pts[-1][2], pts[0][2]
        ret = [pts[-1], (cx, cy, z_end), (cx, cy, z_start), pts[0]]
        add_poly_curve(f"{prefix}_{p.coil_id}_ret", ret, p.wire_radius * 0.72, mats["ret"], col, offset=offset, bevel_res=3)


def build_v0_b_radial_in_scene(mats, offset=(0.0, 0.0, 0.0), prefix="V0B"):
    asm = build_nivel1_stella8()
    col = get_col(f"{prefix}_Piramides_Radiales")
    add_octahedron_frame(asm.octahedra[0], mats["frame"], col, offset=offset)
    ref = asm.pyramids[0]
    edge_a = ref.lattice_edge_a
    d = edge_a / math.sqrt(2.0)
    h_lift = (edge_a - ref.coil_base_edge) * 0.14
    idx = 0
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                idx += 1
                raw_base = [(sx * d, 0.0, 0.0), (0.0, sy * d, 0.0), (0.0, 0.0, sz * d)]
                raw_apex = (sx * d, sy * d, sz * d)
                base3 = [rot_to_vertical(p) for p in raw_base]
                apex = rot_to_vertical(raw_apex)
                bc = v_scale(v_add(v_add(base3[0], base3[1]), base3[2]), 1.0 / 3.0)
                axis = v_unit(v_sub(apex, bc))
                u_ax = v_unit(v_sub(base3[0], bc))
                u_ax = v_unit(v_sub(u_ax, v_scale(axis, v_dot(u_ax, axis))))
                v_ax = v_cross(axis, u_ax)
                parity = sx * sy * sz
                subred = "A" if parity > 0 else "B"
                sense = +1 if parity > 0 else -1
                spec = PyramidCoilSpec(
                    coil_id=f"V0B_{idx}_{subred}",
                    subred=subred,
                    winding_sense=sense,
                    star_id=0,
                    cube_ijk=(sx, sy, sz),
                    cell_base_verts=(base3[0], base3[1], base3[2]),
                    cell_apex_vert=apex,
                    base_center=bc,
                    axis_dir=axis,
                    u_axis=u_ax,
                    v_axis=v_ax,
                    lattice_edge_a=edge_a,
                    height_tet=ref.height_tet,
                    height_coil=ref.height_coil,
                    coil_base_edge=ref.coil_base_edge,
                    n_turns=ref.n_turns,
                    wire_radius=ref.wire_radius,
                    rib_radius=ref.rib_radius,
                    corner_fillet_base=ref.corner_fillet_base,
                )
                _populate_pyramid_geometry(spec, samples_per_turn=36, h_lift_from_base=h_lift)
                m = mats["up"] if subred == "A" else mats["dn"]
                add_poly_curve(f"{prefix}_{spec.coil_id}", spec.winding_pts, spec.wire_radius, m, col, offset=offset)


def build_circular_in_scene(variant, mats, offset=(0.0, 0.0, 0.0), prefix="V1"):
    asm = build_circular_stella_assembly(variant)
    col = get_col(f"{prefix}_{variant}")
    add_octahedron_frame(asm.octahedra[0], mats["frame"], col, offset=offset)
    for c in asm.coils:
        m = mats["up"] if c.subred == "A" else mats["dn"]
        add_poly_curve(f"{prefix}_{c.coil_id}", c.winding_pts, c.wire_radius, m, col, offset=offset)
        add_poly_curve(f"{prefix}_{c.coil_id}_ret", c.coaxial_return_pts, c.wire_radius * 0.72, mats["ret"], col, offset=offset, bevel_res=3)


def add_studio_lights_and_cam(scene, cam_loc, target_loc, ortho=False, ortho_scale=0.35, lens=50.0):
    col = get_col("99_Studio")
    # Luz principal
    l1 = bpy.data.lights.new("KeyLight", type="AREA")
    l1.energy = 180.0
    l1.size = 0.6
    o1 = bpy.data.objects.new("KeyLight", l1)
    o1.location = (target_loc[0] + 0.55, target_loc[1] - 0.65, target_loc[2] + 0.75)
    o1.rotation_euler = (Vector(target_loc) - o1.location).to_track_quat("-Z", "Y").to_euler()
    col.objects.link(o1)

    # Luz de relleno
    l2 = bpy.data.lights.new("FillLight", type="AREA")
    l2.energy = 85.0
    l2.size = 0.8
    o2 = bpy.data.objects.new("FillLight", l2)
    o2.location = (target_loc[0] - 0.60, target_loc[1] + 0.45, target_loc[2] + 0.45)
    o2.rotation_euler = (Vector(target_loc) - o2.location).to_track_quat("-Z", "Y").to_euler()
    col.objects.link(o2)

    # Cámara
    cdata = bpy.data.cameras.new("Cam")
    if ortho:
        cdata.type = "ORTHO"
        cdata.ortho_scale = ortho_scale
    else:
        cdata.type = "PERSP"
        cdata.lens = lens
    cam = bpy.data.objects.new("Cam", cdata)
    cam.location = cam_loc
    cam.rotation_euler = (Vector(target_loc) - cam.location).to_track_quat("-Z", "Y").to_euler()
    col.objects.link(cam)
    scene.camera = cam
    return cam


def create_materials():
    return {
        "up": make_mat("Copper_UP_CCW", (0.85, 0.36, 0.14, 1.0), metallic=0.88, roughness=0.25),
        "dn": make_mat("Cobalt_DN_CW", (0.12, 0.42, 0.78, 1.0), metallic=0.72, roughness=0.28),
        "ret": make_mat("Return_Coax", (0.95, 0.80, 0.22, 1.0), metallic=0.80, roughness=0.30),
        "frame": make_mat("OctFrame_Graphite", (0.16, 0.18, 0.22, 1.0), metallic=0.35, roughness=0.45),
    }


def render_single(variant, stem):
    scene = reset_scene()
    mats = create_materials()
    build_circular_in_scene(variant, mats, offset=(0.0, 0.0, 0.0), prefix=stem)
    add_studio_lights_and_cam(scene, cam_loc=(0.35, -0.44, 0.26), target_loc=(0.0, 0.0, 0.0), lens=50.0)
    blend_path = os.path.join(RENDERS_DIR, f"{stem}.blend")
    png_path = os.path.join(RENDERS_DIR, f"{stem}_iso.png")
    bpy.ops.wm.save_as_mainfile(filepath=blend_path)
    scene.render.filepath = png_path
    bpy.ops.render.render(write_still=True)
    print(f"[OK] Renderizado: {png_path} + {blend_path}")


def render_comparison():
    scene = reset_scene()
    scene.render.resolution_x = 1800
    scene.render.resolution_y = 820
    mats = create_materials()
    # Colocar V0 (-0.27 m), V1 (0.0 m), V2 (+0.27 m) lado a lado a escala real 1:1
    build_v0_in_scene(mats, offset=(-0.27, 0.0, 0.0), prefix="V0")
    build_circular_in_scene("V1_cono_circular_eq_area", mats, offset=(0.0, 0.0, 0.0), prefix="V1")
    build_circular_in_scene("V2_solenoide_circular", mats, offset=(0.27, 0.0, 0.0), prefix="V2")

    # 1. Vista isométrica comparativa (con margen completo a izquierda y derecha)
    cam = add_studio_lights_and_cam(scene, cam_loc=(0.0, -0.98, 0.42), target_loc=(0.0, 0.0, 0.0), lens=50.0)
    blend_path = os.path.join(RENDERS_DIR, "tc02_comparativa_V0_V1_V2.blend")
    iso_png = os.path.join(RENDERS_DIR, "tc02_comparativa_V0_V1_V2_iso.png")
    bpy.ops.wm.save_as_mainfile(filepath=blend_path)
    scene.render.filepath = iso_png
    bpy.ops.render.render(write_still=True)
    print(f"[OK] Comparativa isométrica: {iso_png}")

    # 2. Vista planta cenital XY ortográfica (para verificar C3v y cavidad central abierta)
    cam.data.type = "ORTHO"
    cam.data.ortho_scale = 0.86
    cam.location = (0.0, 0.0, 0.80)
    cam.rotation_euler = (0.0, 0.0, 0.0)
    top_png = os.path.join(RENDERS_DIR, "tc02_comparativa_V0_V1_V2_plantaXY.png")
    scene.render.filepath = top_png
    bpy.ops.render.render(write_still=True)
    print(f"[OK] Comparativa planta XY: {top_png}")


def render_comparison_5():
    """Renderiza las 5 configuraciones de TC-2026-02 lado a lado a escala real 1:1:
    V0-A (Pirámides Coax) | V0-B (Pirámides Radiales) | V1-A (Conos Coax) | V2-A (Cilindros Coax) | V2-B (Cilindros Radiales)."""
    scene = reset_scene()
    scene.render.resolution_x = 2200
    scene.render.resolution_y = 780
    # Fondo transparente (canal alfa) para composición editorial
    scene.render.film_transparent = True
    scene.render.image_settings.color_mode = 'RGBA'
    mats = create_materials()

    xs = [-0.52, -0.26, 0.0, 0.26, 0.52]
    build_v0_in_scene(mats, offset=(xs[0], 0.0, 0.0), prefix="V0A")
    build_v0_b_radial_in_scene(mats, offset=(xs[1], 0.0, 0.0), prefix="V0B")
    build_circular_in_scene("V1_cono_circular_eq_area", mats, offset=(xs[2], 0.0, 0.0), prefix="V1A")
    build_circular_in_scene("V2_solenoide_circular", mats, offset=(xs[3], 0.0, 0.0), prefix="V2A")
    build_circular_in_scene("V2_B_solenoide_radial", mats, offset=(xs[4], 0.0, 0.0), prefix="V2B")

    # 1. Vista isométrica panorámica de las 5 — cámara ~25% más atrás para
    #    que las 5 bobinas salgan 100% completas con margen cómodo a izquierda
    #    y derecha (cero recortes en los extremos).
    cam = add_studio_lights_and_cam(scene, cam_loc=(0.0, -1.94, 0.69), target_loc=(0.0, 0.0, 0.0), lens=50.0)
    blend_path = os.path.join(RENDERS_DIR, "tc02_comparativa_5_configs.blend")
    iso_png = os.path.join(RENDERS_DIR, "tc02_comparativa_5_configs_iso.png")
    bpy.ops.wm.save_as_mainfile(filepath=blend_path)
    scene.render.filepath = iso_png
    bpy.ops.render.render(write_still=True)
    print(f"[OK] Comparativa 5 configs isométrica: {iso_png}")

    # 2. Vista planta cenital XY ortográfica de las 5
    cam.data.type = "ORTHO"
    cam.data.ortho_scale = 1.42
    cam.location = (0.0, 0.0, 1.0)
    cam.rotation_euler = (0.0, 0.0, 0.0)
    top_png = os.path.join(RENDERS_DIR, "tc02_comparativa_5_configs_plantaXY.png")
    scene.render.filepath = top_png
    bpy.ops.render.render(write_still=True)
    print(f"[OK] Comparativa 5 configs planta XY: {top_png}")


def main():
    render_single("V2_B_solenoide_radial", "tc02_V2B_solenoide_radial")
    render_comparison_5()


if __name__ == "__main__":
    main()
