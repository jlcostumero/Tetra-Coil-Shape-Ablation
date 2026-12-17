---
study_id: "TC-2026-02"
slug: "ablacion_forma"
title: "Effect of Winding Geometry on Far-Field Self-Shielding in a Stella Octangula Coil Array: Compact Circular Solenoids vs. Pyramidal Windings"
status: en_curso            # idea | borrador | en_curso | en_revision | publicado_congelado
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
  published_date: null
  github_repo: "https://github.com/jlcostumero/Tetra-Coil-Shape-Ablation"
  github_repo_created: "2026-12-17"
  github_release_tag: null
  zenodo_concept_doi: null
  zenodo_version_dois: {}
  orcid: "0009-0009-6913-6954"
  airr_case_id: null
  airr_status: null
  airr_pdf_sha256: null
  airr_ark_or_url: null
  secret_key_file: null     # ej. airr_TC-2026-02_SUB-XXXX.secret (IGNORADO por Git)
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
