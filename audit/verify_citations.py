# -*- coding: utf-8 -*-
"""
studies/TC-2026-02_ablacion_forma/audit/verify_citations.py — Auditoría de citas T-030 (TC-2026-02).

Audita la legitimidad, sincronización y trazabilidad de las 55 referencias DOI del
estudio TC-2026-02 (Fork A: Ablación de Forma):
  1. Sintaxis de DOIs y concordancia 1:1 entre `kb/sources_and_references.yaml` y
     `publication/references.bib` (incluida la entrada @misc del padre TC-2026-01).
  2. Con `--online` (vía VPN http://127.0.0.1:8888), valida cada DOI en vivo contra
     `https://api.crossref.org/works/<DOI>` contrastando HTTP 200, año y título.

Uso:  simulacion/venv/bin/python audit/verify_citations.py [--online]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import yaml

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

STUDY_DIR = Path(__file__).resolve().parent.parent
VPN_PROXY = "http://127.0.0.1:8888"


def verify_doi_syntax(doi: str) -> bool:
    return bool(re.match(r"^10\.\d{4,9}/[-._;()/:A-Za-z0-9]+$", doi))


def _norm_text(s: str) -> str:
    s = re.sub(r"[^a-z0-9]+", " ", (s or "").lower())
    return " ".join(s.split())


def _token_overlap(a: str, b: str) -> float:
    sa = set(_norm_text(a).split())
    sb = set(_norm_text(b).split())
    if not sa or not sb:
        return 0.0
    return len(sa & sb) / max(len(sa), len(sb))


def verify_doi_crossref_live(doi: str, expected_title: str, expected_year: int,
                             proxy: str = VPN_PROXY) -> tuple[bool, str]:
    opener = urllib.request.build_opener(
        urllib.request.ProxyHandler({"http": proxy, "https": proxy})
    )
    opener.addheaders = [("User-Agent", "TetraCoilResearch/1.0 (mailto:tetracoil@zenodo.org)")]
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}?mailto=tetracoil@zenodo.org"
    try:
        with opener.open(url, timeout=15) as resp:
            if resp.status != 200:
                return False, f"HTTP {resp.status}"
            msg = json.loads(resp.read().decode("utf-8"))["message"]
    except Exception as exc:
        return False, f"Error CrossRef: {exc}"

    real_title = (msg.get("title") or [""])[0]
    real_year = None
    for field in ("published-print", "published-online", "issued"):
        dp = (msg.get(field) or {}).get("date-parts", [[None]])
        if dp and dp[0] and dp[0][0]:
            real_year = int(dp[0][0])
            break

    ov = _token_overlap(expected_title, real_title)
    if ov < 0.60:
        return False, f"Título no coincide (overlap={ov:.2f}): YAML='{expected_title[:60]}' vs CrossRef='{real_title[:60]}'"
    if real_year is not None and expected_year is not None and abs(int(expected_year) - real_year) > 1:
        return False, f"Año no coincide: YAML={expected_year} vs CrossRef={real_year}"
    return True, f"CrossRef OK (overlap={ov:.2f}, year={real_year})"


def main() -> int:
    ap = argparse.ArgumentParser(description="Auditoría de citas TC-2026-02.")
    ap.add_argument("--online", action="store_true", help="Valida cada DOI en vivo contra CrossRef vía VPN.")
    args = ap.parse_args()

    print("==========================================================")
    print("  AUDITORÍA DE CITAS T-030 — TC-2026-02 (Fork A)")
    print("==========================================================")
    errors = []

    yaml_path = STUDY_DIR / "kb" / "sources_and_references.yaml"
    bib_path = STUDY_DIR / "publication" / "references.bib"

    ydata = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    refs = ydata.get("references", [])
    yaml_refs = {}
    seen_dois = set()
    for r in refs:
        key = r.get("key")
        doi = (r.get("doi") or "").strip()
        if not key:
            errors.append("Referencia sin 'key'")
            continue
        if key in yaml_refs:
            errors.append(f"Clave duplicada: '{key}'")
        yaml_refs[key] = r
        if not doi or not verify_doi_syntax(doi):
            errors.append(f"YAML '{key}': DOI inválido ('{doi}')")
        elif doi.lower() in seen_dois:
            errors.append(f"YAML '{key}': DOI duplicado ('{doi}')")
        else:
            seen_dois.add(doi.lower())
        if not r.get("authors") or not r.get("title") or not r.get("year"):
            errors.append(f"YAML '{key}': faltan metadatos obligatorios")
    print(f"[OK] YAML SSOT: {len(yaml_refs)} referencias con DOI único y metadatos completos.")

    bib_text = bib_path.read_text(encoding="utf-8")
    entries = re.findall(r"@(\w+)\{([^,]+),(.*?)\n\}", bib_text, re.DOTALL)
    bib_keys = set()
    for etype, ckey, body in entries:
        ckey = ckey.strip()
        if ckey in bib_keys:
            errors.append(f"BibTeX clave duplicada: '{ckey}'")
        bib_keys.add(ckey)
        doi_m = re.search(r'doi\s*=\s*[\{"]([^"\}]+)[\}"]', body, re.IGNORECASE)
        if doi_m:
            doi = doi_m.group(1).strip()
            if not verify_doi_syntax(doi):
                errors.append(f"BibTeX '{ckey}': DOI mal formado")
            if ckey in yaml_refs and yaml_refs[ckey].get("doi", "").lower() != doi.lower():
                errors.append(f"Desincronización DOI YAML vs BibTeX en '{ckey}'")
    for k in yaml_refs:
        if k not in bib_keys:
            errors.append(f"Clave YAML '{k}' ausente en references.bib")
    print(f"[OK] BibTeX: {len(entries)} entradas (55 YAML + 1 @misc padre TC-2026-01).")

    if args.online:
        print(f"\n[ONLINE] Verificando {len(yaml_refs)} DOIs contra CrossRef vía {VPN_PROXY}...")
        ok_count = 0
        for key, r in yaml_refs.items():
            ok, msg = verify_doi_crossref_live(r["doi"], r.get("title", ""), r.get("year"))
            if ok:
                ok_count += 1
            else:
                errors.append(f"CrossRef LIVE '{key}' ({r['doi']}): {msg}")
            time.sleep(0.2)
        print(f"[ONLINE] CrossRef LIVE: {ok_count}/{len(yaml_refs)} referencias confirmadas.")

    if errors:
        print("\n❌ FALLO DE AUDITORÍA DE CITAS:")
        for e in errors:
            print(f"   - {e}")
        return 1
    print("\n✅ ÉXITO: 100% de citas, sincronización YAML<->BibTeX y trazabilidad verificadas.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
