# TC-2026-02 — Effect of Winding Geometry on Far-Field Self-Shielding in a Stella Octangula Coil Array

[![DOI](https://zenodo.org/badge/github/1500770263.svg)](https://doi.org/10.5281/zenodo.25338225)

Fork A del estudio padre TC-2026-01 (arreglo de 8 pirámides tetraédricas sobre un
octaedro, Config. A coaxial vertical). Este estudio aísla la **forma del conductor**
manteniendo fija la topología de ocho bobinas y evalúa siete configuraciones a igual
potencia disipada $P=0.6697$ W a 100 kHz:

- **V0-A** pirámide (axial), **V0-B** pirámide (hedgehog radial),
- **V1-A** pirámide cónica (axial),
- **V2-A** solenoide circular (axial), **V2-B** solenoide circular (hedgehog radial),
- **XYZ** Helmholtz triaxial (línea base pública), **AH-6** anti-Helmholtz (referencia).

## Contenido del paquete

- `paper_tc202602.tex` / `paper_tc202602.pdf` — manuscrito IMRaD (inglés).
- `metrics_macros.tex` — macros SSOT (cero números hardcodeados en el manuscrito).
- `summary_metrics.json` — métricas deterministas + Monte Carlo (SSOT numérico).
- `references.bib` — 56 entradas BibTeX (55 verificadas contra CrossRef + 1 @misc del padre).
- `resumen_ejecutivo_es.md` — resumen ejecutivo en español.
- `figures/` — 4 figuras vectoriales/PNG sin EXIF.
- `manifest.json` — manifiesto SHA-256 de reproducibilidad (15 archivos).

## Reproducibilidad

```bash
simulacion/venv/bin/python3 scripts/t020_completo.py          # simulación completa (~14 min)
simulacion/venv/bin/python3 scripts/t020_completo.py --plot-only  # figuras + macros desde JSON
simulacion/venv/bin/python3 scripts/t010_bibliografia.py      # regenera references.bib desde YAML
simulacion/venv/bin/python3 audit/t030_audit.py               # QA integral + manifest
```

Compilación del manuscrito (Tectonic 0.17.0, imagen `investigador-autonomo:latest` + VPN):

```bash
docker run --rm --network container:vpn_proton -v "$PWD:/w" -w /w \
  investigador-autonomo:latest tectonic paper_tc202602.tex
```

## Citación y DOI

- **Repositorio:** [`jlcostumero/Tetra-Coil-Shape-Ablation`](https://github.com/jlcostumero/Tetra-Coil-Shape-Ablation) — Release `v1.0.0`.
- **Zenodo Concept DOI:** [`10.5281/zenodo.25338225`](https://doi.org/10.5281/zenodo.25338225) (`v1.0.0`: [`10.5281/zenodo.25338226`](https://doi.org/10.5281/zenodo.25338226)).
- **Estudio padre TC-2026-01:** DOI [`10.5281/zenodo.25249330`](https://doi.org/10.5281/zenodo.25249330) · AIRR.SCIENCE [`ARR-2026-4R82ZJE6HS99GR3K`](https://airr.science/papers/ARR-2026-4R82ZJE6HS99GR3K/).

## Licencia

CC-BY-4.0 (ver `LICENSE`). Autor: José Luis Costumero Burgos — Independent researcher,
ORCID 0009-0009-6913-6954.
