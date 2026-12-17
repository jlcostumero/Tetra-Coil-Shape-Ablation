# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/scripts/t010_bibliografia.py

Genera `publication/references.bib` de TC-2026-02 de forma DETERMINISTA desde
`kb/sources_and_references.yaml` (SSOT bibliográfico del estudio). Cero entradas
escritas a mano: cada entrada BibTeX se deriva 1:1 del YAML verificado.

Uso:  simulacion/venv/bin/python scripts/t010_bibliografia.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import yaml

STUDY_DIR = Path(__file__).resolve().parent.parent
YAML_PATH = STUDY_DIR / "kb" / "sources_and_references.yaml"
BIB_PATH = STUDY_DIR / "publication" / "references.bib"


def bib_type(t: str) -> str:
    return {
        "article": "article",
        "book": "book",
        "chapter": "incollection",
        "paper-conference": "inproceedings",
    }.get(t, "misc")


def esc(s: str) -> str:
    """Escapa llaves y corchetes anidados para BibTeX."""
    return str(s).replace("{", "\\{").replace("}", "\\}")


def build_entry(r: dict) -> str:
    key = r["key"]
    t = bib_type(r.get("type", "misc"))
    lines = [f"@{t}{{{key},"]
    lines.append(f"  author    = {{{esc(r['authors'])}}},")
    lines.append(f"  title     = {{{esc(r['title'])}}},")
    if t == "article":
        lines.append(f"  journal   = {{{esc(r.get('journal', ''))}}},")
        if r.get("volume"):
            lines.append(f"  volume    = {{{esc(r['volume'])}}},")
        if r.get("number"):
            lines.append(f"  number    = {{{esc(r['number'])}}},")
        if r.get("pages"):
            lines.append(f"  pages     = {{{esc(r['pages'])}}},")
    elif t == "inproceedings":
        lines.append(f"  booktitle = {{{esc(r.get('booktitle', ''))}}},")
        if r.get("pages"):
            lines.append(f"  pages     = {{{esc(r['pages'])}}},")
    elif t == "incollection":
        lines.append(f"  booktitle = {{{esc(r.get('booktitle', ''))}}},")
        if r.get("pages"):
            lines.append(f"  pages     = {{{esc(r['pages'])}}},")
        if r.get("publisher"):
            lines.append(f"  publisher = {{{esc(r['publisher'])}}},")
    elif t == "book":
        if r.get("publisher"):
            lines.append(f"  publisher = {{{esc(r['publisher'])}}},")
    lines.append(f"  year      = {{{esc(r['year'])}}},")
    lines.append(f"  doi       = {{{esc(r['doi'])}}}")
    lines.append("}")
    return "\n".join(lines)


# Entrada @misc citable del paper padre TC-2026-01 (DOI Zenodo verificado).
PARENT_ENTRY = """@misc{tc202601_parent,
  author    = {Costumero Burgos, Jos{\\'e} Luis},
  title     = {Self-Shielded Stella Octangula Coil Array: Far-Field Suppression with an Open Working Cavity and Current-Control Requirements},
  year      = {2026},
  doi       = {10.5281/zenodo.25249330},
  note      = {Parent study of TC-2026-02 (Fork A: Coil Shape Ablation). AIRR.SCIENCE, ARR-2026-4R82ZJE6HS99GR3K, v1 (2026-12-16); Zenodo Concept DOI: 10.5281/zenodo.25249330.}
}"""


def main() -> None:
    data = yaml.safe_load(YAML_PATH.read_text(encoding="utf-8"))
    refs = data["references"]
    header = (
        "% references.bib — TC-2026-02 (Fork A: Ablación de Forma)\n"
        "% Generado deterministicamente desde kb/sources_and_references.yaml "
        f"({len(refs)} referencias con DOI verificado en vivo contra CrossRef API, 2026-12-16).\n"
        "% Estudio padre: TC-2026-01 (10.5281/zenodo.25249330).\n\n"
    )
    body = "\n\n".join(build_entry(r) for r in refs) + "\n\n" + PARENT_ENTRY + "\n"
    BIB_PATH.parent.mkdir(parents=True, exist_ok=True)
    BIB_PATH.write_text(header + body, encoding="utf-8")
    print(f"[OK] Generado {BIB_PATH} con {len(refs)} entradas BibTeX (1:1 con YAML) + 1 @misc del padre TC-2026-01.")


if __name__ == "__main__":
    main()
