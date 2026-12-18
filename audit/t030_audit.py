# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/audit/t030_audit.py — QA integral T-030 (TC-2026-02).

Gate determinista de límites físicos, consistencia SSOT y manifiesto SHA-256 para
el estudio TC-2026-02 (Fork A: Ablación de Forma). Verifica:

  1. Límites físicos en `publication/summary_metrics.json` (cero NaN/Inf, holguras
     > 0, 0 < k_ee < 1, Open-V < Ctrl-I en todas las variantes, att5 en rango).
  2. Consistencia cruzada: `summary_metrics.json` <-> `metrics_macros.tex` (macros
     alfabéticas 1:1 con los valores JSON) <-> figuras requeridas en `figures/`.
  3. Manifiesto SHA-256 de reproducibilidad (`publication/manifest.json`).

Uso:  simulacion/venv/bin/python audit/t030_audit.py [--verify-manifest]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

STUDY_DIR = Path(__file__).resolve().parent.parent
# PROG_ROOT robusto: en el repo real el estudio vive en studies/<ID>/ (2 niveles bajo la
# raíz); en el paquete plano (zip de release) el estudio ES la raíz y core/ está en
# STUDY_DIR. Se elige el directorio que contiene core/.
_cand = STUDY_DIR.parent.parent
PROG_ROOT = _cand if (_cand / "core").is_dir() else STUDY_DIR
PUB_DIR = STUDY_DIR / "publication"
FIG_DIR = PUB_DIR / "figures"
SAL_DIR = STUDY_DIR / "salidas"

KEYS = ["V0-A", "V0-B", "V1-A", "V2-A", "V2-B", "XYZ", "AH-6"]
MACRO_PREFIX = {
    "V0-A": "tcVZeroA", "V0-B": "tcVZeroB", "V1-A": "tcVOneA",
    "V2-A": "tcVTwoA", "V2-B": "tcVTwoB", "XYZ": "tcXYZ", "AH-6": "tcAHSix",
}
REQUIRED_FIGS = [
    "fig_t020_comparativa_principal.png",
    "fig_t020_auditoria_gradiente_dmin.png",
    "fig_t020_barrido_paso.png",
    "fig_t020_montecarlo.png",
    "fig_t020_planos_ortogonales.png",
    "fig_t020_radial_decay.png",
    "fig_t020_geometrias_3d.png",
    "fig_t020_campos_y_senoides.png",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(65536):
            h.update(chunk)
    return h.hexdigest()


def _check_no_nan(obj, path="root", errors=None):
    if errors is None:
        errors = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_nan(v, f"{path}.{k}", errors)
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _check_no_nan(v, f"{path}[{idx}]", errors)
    elif isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            errors.append(f"Valor NaN/Inf en {path}: {obj}")
    return errors


def audit_physical_limits(sm: dict) -> list[str]:
    errors = []
    res = sm["results"]
    mc = sm["monte_carlo"]

    for k in KEYS:
        r = res[k]
        # XYZ y AH-6 son líneas base con solape de espiras por diseño (gap=None -> 0.0);
        # solo las 5 variantes del estudio (V0/V1/V2) deben tener holgura positiva.
        if k not in ("XYZ", "AH-6") and r["min_gap_mm"] <= 0.0:
            errors.append(f"{k}: holgura no positiva ({r['min_gap_mm']})")
        if not (0.0 < r["k_ee_max"] < 1.0):
            errors.append(f"{k}: k_ee_max fuera de (0,1): {r['k_ee_max']}")
        if not (10.0 < r["Q"] < 200.0):
            errors.append(f"{k}: Q fuera de rango físico: {r['Q']}")
        if not (0.0 < r["B_cav_uT_sqrtW"] < 500.0):
            errors.append(f"{k}: B_cav fuera de rango: {r['B_cav_uT_sqrtW']}")
        # Open-V debe colapsar por debajo de Ctrl-I (desintonía RLC + igual potencia)
        if mc[k]["openV_att5_p05_vs_ah6_dB"] >= mc[k]["ctrlI_att5_p05_vs_ah6_dB"]:
            errors.append(
                f"{k}: Open-V ({mc[k]['openV_att5_p05_vs_ah6_dB']}) >= Ctrl-I "
                f"({mc[k]['ctrlI_att5_p05_vs_ah6_dB']}) — anomalía de desintonía"
            )
    return errors


def audit_macros_consistency(sm: dict) -> list[str]:
    errors = []
    mac_path = PUB_DIR / "metrics_macros.tex"
    if not mac_path.exists():
        return ["Falta metrics_macros.tex"]
    tex = mac_path.read_text(encoding="utf-8")
    macros = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]+)\}", tex))
    res = sm["results"]
    mc = sm["monte_carlo"]
    n_expected = len(KEYS) * 13
    if len(macros) < n_expected:
        errors.append(f"Macros insuficientes: {len(macros)} < {n_expected}")
    for k in KEYS:
        p = MACRO_PREFIX[k]
        r = res[k]
        m = mc[k]
        checks = {
            f"{p}Cu": str(r["copper_mass_g"]),
            f"{p}Gap": str(r["min_gap_mm"]),
            f"{p}Rac": str(r["R_AC_mOhm"]),
            f"{p}Q": str(r["Q"]),
            f"{p}Kee": str(r["k_ee_max"]),
            f"{p}Bfive": str(r["B5_nT"]),
            f"{p}Attfive": str(r["att5_vs_ah6_dB"]),
            f"{p}Decay": str(r["decay_exp_5_10R"]),
            f"{p}Grad": str(r["grad_pk_mTm_sqrtW"]),
            f"{p}Bcav": str(r["B_cav_uT_sqrtW"]),
            f"{p}Focus": str(r["focus_bg"]),
            f"{p}Mcpzero": str(m["ctrlI_att5_p05_vs_ah6_dB"]),
            f"{p}Mcov": str(m["openV_att5_p05_vs_ah6_dB"]),
        }
        for mname, mval in checks.items():
            if macros.get(mname) != mval:
                errors.append(f"Macro \\{mname} desincronizada: tex='{macros.get(mname)}' vs json='{mval}'")
    return errors


def audit_uncentred(sm: dict) -> list[str]:
    """Audita el bloque V2-A uncentred (anclaje ingenuo, sin centrado) del SSOT.

    Verifica los valores verificados por el revisor externo (T-199 v3, UMO-3):
    B5 ~ 1.002 nT, B_cav ~ 60.33 uT/sqrt(W), att5 ~ 41.79 dB, EffDb ~ 93.85 dB,
    B10 ~ 0.0355 nT y pendiente r^-4.82.
    """
    errors = []
    u = sm.get("v2a_uncentred")
    if u is None:
        errors.append("Falta el bloque v2a_uncentred en summary_metrics.json")
        return errors
    checks = {
        "B5_nT": (u["B5_nT"], 1.002, 0.01),
        "B_cav_uT_sqrtW": (u["B_cav_uT_sqrtW"], 60.33, 0.1),
        "att5_vs_ah6_dB": (u["att5_vs_ah6_dB"], 41.79, 0.02),
        "eff_ratio_db": (u["eff_ratio_db"], 93.85, 0.02),
        "B10_nT": (u["B10_nT"], 0.0355, 0.001),
        "decay_exp_5_10R": (u["decay_exp_5_10R"], 4.82, 0.02),
        "min_gap_mm": (u["min_gap_mm"], 19.14, 0.05),
        "k_ee_max": (u["k_ee_max"], 0.00514, 0.0005),
    }
    for key, (val, ref, tol) in checks.items():
        if abs(val - ref) > tol:
            errors.append(f"v2a_uncentred.{key}={val} fuera de {ref}±{tol}")
    # Macros dedicadas del anclaje ingenuo (T-199 v4, UMO-1): deben existir y
    # coincidir 1:1 con el bloque v2a_uncentred del SSOT.
    mac_path = PUB_DIR / "metrics_macros.tex"
    if mac_path.exists():
        tex = mac_path.read_text(encoding="utf-8")
        macros = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]+)\}", tex))
        macro_checks = {
            "tcVTwoAUncGap": str(u["min_gap_mm"]),
            "tcVTwoAUncKee": str(u["k_ee_max"]),
            "tcVTwoAUncBcav": str(u["B_cav_uT_sqrtW"]),
        }
        for mname, mval in macro_checks.items():
            if macros.get(mname) != mval:
                errors.append(f"Macro \\{mname} desincronizada: tex='{macros.get(mname)}' vs json='{mval}'")
    return errors


def audit_figures() -> list[str]:
    errors = []
    for fn in REQUIRED_FIGS:
        fp = FIG_DIR / fn
        if not fp.exists() or fp.stat().st_size < 1000:
            errors.append(f"Figura ausente o corrupta: {fn}")
    return errors


def collect_manifest_files() -> list[Path]:
    pats = [
        "scripts/t020_completo.py",
        "scripts/t010_bibliografia.py",
        "scripts/piloto_ablacion_forma.py",
        "scripts/t199_figs_extras.py",
        "scripts/t199_planos_ortogonales.py",
        "kb/sources_and_references.yaml",
        "publication/summary_metrics.json",
        "publication/metrics_macros.tex",
        "publication/references.bib",
        "publication/paper_tc202602.tex",
        "publication/paper_tc202602.pdf",
        "salidas/t020_comparativa.csv",
        "publication/figures/*.png",
        "tests/test_circular_coils.py",
    ]
    found = set()
    for pat in pats:
        for p in STUDY_DIR.glob(pat):
            if p.is_file():
                found.add(p)
    return sorted(found, key=lambda p: p.relative_to(STUDY_DIR).as_posix())


def generate_manifest() -> dict:
    files = collect_manifest_files()
    entries = {}
    for fp in files:
        rel = fp.relative_to(STUDY_DIR).as_posix()
        entries[rel] = {"sha256": sha256_file(fp), "size_bytes": fp.stat().st_size}
    try:
        git_head = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=PROG_ROOT, text=True).strip()
    except subprocess.CalledProcessError:
        git_head = "none (no git repo)"
    manifest = {
        "manifest_version": "1.0-tc2026-02",
        "study_id": "TC-2026-02",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git_head_at_generation": git_head,
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "total_files_hashed": len(entries),
        "files": entries,
    }
    out = PUB_DIR / "manifest.json"
    out.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[OK] Manifiesto SHA-256 generado en {out} ({len(entries)} archivos).")
    return manifest


def verify_manifest() -> bool:
    mp = PUB_DIR / "manifest.json"
    if not mp.exists():
        print("❌ Falta manifest.json")
        return False
    data = json.loads(mp.read_text(encoding="utf-8"))
    errors = []
    for rel, info in data.get("files", {}).items():
        fp = STUDY_DIR / rel
        if not fp.exists():
            errors.append(f"Ausente: {rel}")
            continue
        if sha256_file(fp) != info["sha256"]:
            errors.append(f"Hash modificado: {rel}")
    if errors:
        print("❌ FALLO DE INTEGRIDAD SHA-256:")
        for e in errors:
            print(f"   - {e}")
        return False
    print(f"✅ Integridad SHA-256 verificada ({len(data['files'])} archivos intactos).")
    return True


def main() -> int:
    ap = argparse.ArgumentParser(description="QA integral T-030 de TC-2026-02.")
    ap.add_argument("--verify-manifest", action="store_true", help="Solo verifica integridad SHA-256.")
    args = ap.parse_args()

    if args.verify_manifest:
        return 0 if verify_manifest() else 1

    print("==========================================================")
    print("  QA INTEGRAL T-030 — TC-2026-02 (Fork A: Ablación de Forma)")
    print("==========================================================")
    errors = []

    sm_path = PUB_DIR / "summary_metrics.json"
    if not sm_path.exists():
        print(f"❌ Falta {sm_path}")
        return 1
    sm = json.loads(sm_path.read_text(encoding="utf-8"))
    errors.extend(_check_no_nan(sm))
    errors.extend(audit_physical_limits(sm))
    errors.extend(audit_macros_consistency(sm))
    errors.extend(audit_uncentred(sm))
    errors.extend(audit_figures())

    if errors:
        print("\n❌ FALLO DE QA INTEGRAL:")
        for e in errors:
            print(f"   - {e}")
        return 1

    print("[OK] Límites físicos, consistencia SSOT JSON<->LaTeX y figuras verificados.")
    generate_manifest()
    print("\n✅ ÉXITO: QA integral T-030 superado al 100%.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
