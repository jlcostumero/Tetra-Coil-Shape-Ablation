---
study_id: "TC-2026-02"
slug: "ablacion_forma"
title: "Effect of Winding Geometry on Far-Field Self-Shielding in a Stella Octangula Coil Array: Compact Circular Solenoids vs. Pyramidal Windings"
status: publicado_congelado   # idea | borrador | en_curso | en_revision | publicado_congelado
created_at: "2026-12-16"
parent_studies:
  - id: "TC-2026-01"
    doi: "10.5281/zenodo.25249330"
    git_tag: "v1.0-tc2026-01-published"
    evidence_paths:
      - "publication/summary_metrics.json"
ip_policy: publicacion_defensiva   # publicacion_defensiva | evaluar_antes_de_publicar
target_github_repo: "jlcostumero/Tetra-Coil-Shape-Ablation"
shared_core_modules:
  - "core/__init__.py"
  - "core/geometry_core.py"
  - "simulacion/em_core.py"
  - "engine/ortho_blueprint.py"
publication_registry:
  published_date: "2026-12-17"
  github_repo: "https://github.com/jlcostumero/Tetra-Coil-Shape-Ablation"
  github_repo_created: "2026-12-17"
  github_release_tag: "v1.1.0"
  github_release_id: 487015052
  github_release_pdf_asset: "paper_tc202602.pdf v2 (asset 897793671, 3387824 bytes, SHA-256 e5ccab19df9d97208f6abdb5c03df711e57bc877be7db6f6b80822d758a8d98c)"
  github_release_tag_v3: "v1.2.0"
  github_release_id_v3: 487158253
  github_release_pdf_asset_v3: "paper_tc202602.pdf v3 (asset 898310583, 3418375 bytes, SHA-256 875c381f6f4ef7f621fae6c4436f15eabc18a9998304f4957f23d0134962e333)"
  github_main_v3: "8b999a4"
  zenodo_concept_doi: "10.5281/zenodo.25338225"
  zenodo_version_dois:
    v1.0.0: "10.5281/zenodo.25338226"
    v1.1.0: null   # pendiente: Zenodo procesa el webhook de release v1.1.0
    v1.2.0: null   # pendiente: revisión v3 (AIRR.SCIENCE Revision 3)
  zenodo_badge_url: "https://zenodo.org/badge/github/1500770263.svg"
  orcid: "0009-0009-6913-6954"
  airr_case_id: "SUB-8A9B3019D8D87539"
  airr_status: "under_review (rev 1, safety checks: clean, 2026-12-17 18:07 UTC)"
  airr_pdf_sha256: "faf65c4df2eb734bbb72e3191cc7650dfb46bf7a368bb370054779a21591979d"
  airr_ark_or_url: "https://submit.airr.science/case/SUB-8A9B3019D8D87539"
  secret_key_file: "airr_TC-2026-02_SUB-8A9B3019D8D87539.secret"
---

# TC-2026-02 — Coil-Shape Ablation in Self-Shielded Stella Octangula Arrays: Pyramidal vs. Circular/Conical Windings and Go/No-Go Evaluation

> **Ficha de entrada única para agentes (Antigravity / OpenCode).**
> Lee [`AGENTS.md`](../../AGENTS.md) (reglas globales del programa) + este archivo + [`estado.md`](estado.md). **No modifiques estudios con estado `publicado_congelado`.**

## 1. Pregunta Científica y Motivación
*(Definir claramente qué pregunta única responde este estudio y qué aporta respecto a `TC-2026-01`.)*

## 2. Alcance Estricto (In-Scope / Out-of-Scope)
- **In-Scope:**
  - *(Listar topologías, métricas y baselines exactos.)*
- **Out-of-Scope:**
  - *(Listar qué queda fuera de este documento y cualquier hipótesis especulativa excluida.)*

## 3. Evidencias Heredadas (Solo Lectura)
- **Estudio padre:** `TC-2026-01` (DOI: `10.5281/zenodo.25249330`, tag Git: `v1.0-tc2026-01-published`).
- Los archivos en `evidence_paths` se leen en modo solo lectura como línea base verificada; nunca se reescriben.

## 4. Puertas Humanas Obligatorias
1. **Puerta Humana 1 (`T-000`):** Aprobación del prerregistro y umbrales falsables en `docs/T-000_prerregistro.md`.
2. **Puerta Humana 2 (`T-015` + Piloto):** Validación de piloto fail-fast, bibliografía DOI y diagramas.
3. **Puerta Humana 3 (`T-030`):** QA integral + recálculo independiente sin código compartido + `manifest.json` SHA-256.
4. **Puerta Final (`T-199`):** 4 rondas adversariales, decisión PI, paquete limpio → repo propio `jlcostumero/Tetra-Coil-Shape-Ablation` → Zenodo DOI propio → AIRR.SCIENCE.
