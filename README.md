# spatial-embryo

A modular, reproducible Nextflow (DSL2) pipeline running whole-mouse-embryo
Slide-seqV2 data through a standard spatial transcriptomics workflow, with the
goal of integrating spatial data against annotated single-cell references.

> **Status:** Phase 1 built and running. Phases 2–4 planned (see Roadmap).

---

## Motivation

Two major questions drive this project:

1. **Integrate spatial data with single-cell data** — can annotated scRNA-seq
   cell types be mapped onto spatial coordinates?
2. **Extract spatial insight relevant to sibling scRNA-seq projects** — where do
   cardiopharyngeal populations of interest actually sit in the embryo?

Sibling projects: `kdr-mef2c-cardiopharyngeal-mesoderm`,
`tbx1-depleted-cardiopharyngeal-mesoderm`,
`mesodermal-derived-endothelial-clusters`,
`spatial-cardiopharyngeal` (first spatial exploration; this pipeline is the
standard-workflow successor).

---

## Data

| | |
|---|---|
| **Source** | Sampath Kumar, Abhishek, et al. Spatiotemporal transcriptomic maps of whole mouse embryos at the onset of organogenesis.Nature Genetics 55.7 (2023): 1176-1185.|
| **Repository** | CZ CELLxGENE (analysis-ready `.h5ad`); raw data GEO **GSE197353** |
| **Assay** | Slide-seqV2 (bead-array, ~10 µm beads, imageless) |
| **Stage** | E9.5 (E8.5 / E9.0 also available upstream) |
| **Genotype** | Wild-type, whole embryo |

### Working slice set

Three E9.5 slices, confirmed **biological replicates** (distinct embryos via
`donor_id`). One section per embryo. Slices are **not merged** — each is
processed independently and compared at the results level.

| Slice ID | Puck | Donor | Beads |
|---|---|---|---|
| `E9_5_rep1_201112_02` | 201112_02 | mouse004 | 16,931 |
| `E9_5_rep2_201104_39` | 201104_39 | mouse003 | 17,628 |
| `E9_5_rep3_201104_31` | 201104_31 | mouse002 | 15,516 |

CELLxGENE hosts **14** E9.5 slices in total. Slice selection is empirical:
score candidate slices for the regions of interest and keep those with
well-captured anatomy (metadata does not indicate which section plane a puck
captured). Record `donor_id` for any added slice — some embryos were sectioned
serially, so additional slices are not automatically independent replicates.

> **Note:** GEO lists only 6 E9.5 pucks; CELLxGENE lists 14, including the three
> used here. Download from **CELLxGENE**.

---

## Repository structure

```
spatial-embryo/
├── params/
│   └── samples.yml            # single source of truth for slices
├── raw_data/                  # .h5ad slices (git-ignored; see Data)
├── results/                   # pipeline outputs (git-ignored)
└── phase1/
    ├── main.nf
    ├── nextflow.config
    └── bin/
        ├── 01_load_and_annotate.R
        ├── 02_qc_metrics.R
        ├── 03_filter.R
        └── 04_normalize.R
```

---

## Phase 1 — Per-slice QC & preprocessing

| Step | Process | Purpose |
|---|---|---|
| 01 | `LOAD_AND_ANNOTATE` | `.h5ad` → Seurat (**raw counts**), Ensembl→symbol rename, inject slice metadata |
| 02 | `VISUALIZE_QC` | compute nCount / nFeature / percent.mt; QC plots with candidate thresholds overlaid |
| 03 | `FILTER_CELLS` | apply thresholds from config; before/after summary |
| 04 | `NORMALIZE_DATA` | LogNormalize + variable features → analysis-ready object |

---

### Usage

```bash
cd phase1
nextflow run main.nf -profile docker
```

**Two-pass intent.** Thresholds start permissive. Run once, inspect
`results/phase1/02_visualize_qc/*_qc_plots.pdf` and `*_qc_summary.csv`, set real
thresholds in `nextflow.config`, then re-run with `-resume`.

Thresholds live in `phase1/nextflow.config`:
- global → `params.defaults { ... }`
- per-slice → `params.samples { <slice_id> { ... } }`

Nothing is hardcoded in the R scripts; a missing threshold fails loudly.

---

## Roadmap

- [x] **Phase 1** — per-slice QC & preprocessing
- [ ] **Phase 2** — scale → PCA → neighbours → spatial-domain clustering → UMAP
- [ ] **Phase 3** — single-cell integration (RCTD / `spacexr`) against an annotated **WT-only** scRNA-seq reference
- [ ] **Phase 4** — spatial interpretation; cross-replicate consistency; linking to perturbation-affected populations from sibling projects

---

### Phase 3 design notes (decided, not yet built)

- **Method:** RCTD (`spacexr`) — the field-standard choice for Slide-seq, which
  sits near but not exactly at single-cell resolution.
- **Reference:** **wild-type only.** Including cKO cells would bake
  perturbation-altered states into the definition of "normal" cell identity.
  cKO findings guide *which* populations to examine spatially; they do not
  define the reference.
- **Lineage match not required.** RCTD matches transcriptional profiles, not
  lineage labels. A whole-embryo spatial section contains the reference's cell
  types regardless of how the reference was sorted.
- **Coverage caveat:** a cardiopharyngeal-only reference is narrower than a
  whole embryo, so assignments outside the region of interest are unreliable.
  Either broaden the reference (whole-embryo atlas) or restrict interpretation
  to the spatially-identified region.
- **Resolution ceiling:** signal is regional, not per-bead. Frame conclusions as
  "this region is enriched for cell type X," not "this bead is an X."

---

## Environment

| | |
|---|---|
| Nextflow | ≥ 24.04 (developed on 26.04) |
| Docker image | `gideondocker98/spatial-omics:latest` |
| Base image | `mambaorg/micromamba` (unified R + Python env) |
| Key R packages | Seurat v5, schard, bioconductor-rhdf5, tidyverse, optparse, glue, fs, patchwork |
| Hardware | macOS M3 Max (native arm64) |

No local R installation required.

---

## Known issues & environment notes

| Issue | Cause | Resolution |
|---|---|---|
| **`adata.X` is normalized, not counts** | These CELLxGENE deposits store log-normalized values in `X` (non-integer, max ≈ 7.3) and integer UMI counts in `.raw` (max ≈ 1698). Loading `X` makes QC metrics meaningless *and* causes double normalization at step 04. | Load with `schard::h5ad2seurat(..., use.raw = TRUE)`. Step 01 asserts the matrix is integer and fails loudly otherwise. |
| **`procps` missing in image** | Nextflow's task wrapper requires `ps` for metrics collection. Without it the wrapper aborts *before* running the task script — exit 1, no output, empty logs. Presents misleadingly as a silent script failure. | Install `procps` in the image (as the sibling Bioconductor image does). |
| **`-u $(id -u):$(id -g)` breaks the micromamba image** | The image's default user is `mambauser`; forcing an arbitrary host UID leaves no home directory and R fails to start before producing output. Works fine on the Bioconductor-based sibling image. | Omit the `-u` runOption for this image. |
| **SeuratDisk defunct** | `LoadH5Seurat()` calls the `slot=` argument of `GetAssayData()`, defunct in SeuratObject ≥ 5.0.0. | Use `schard` instead. |
| **schard builds a v3/v4 Assay** | `rownames<-` silently no-ops on legacy assays, so the symbol rename doesn't take. | Convert to `Assay5` before renaming; assert rownames are no longer Ensembl-like. |
| **Nextflow 26.04 strict parser** | Rejects top-level `def` in `nextflow.config`, and requires `workflow.onComplete` handlers be defined inside the entry workflow **as an assignment** (`= { ... }`). | Static provenance filenames; handler assigned inside `workflow { }`. |

### Caveats

- **Slide-seq sparsity is expected.** ~10 µm randomly-positioned beads, low
  per-bead depth, common dropout. Feature plots look sparse rather than
  confluent; the irregular non-gridded scatter is a platform signature.
- **The grey field in spatial plots is the tissue outline** — beads under tissue
  with low/zero expression of the plotted gene. A coherent silhouette is a free
  coordinate-integrity check.
- **Coordinate orientation is not anatomically anchored.** A coherent tissue
  shape cannot rule out a mirror or rotation. Cross-check against an independent
  reference before making anterior/posterior or left/right calls.
- **The atlas is wild-type and not lineage-enriched.** Spatial findings describe
  the published embryos; extending them to sibling-project genotypes is an
  inference, not a direct observation.

---

## Citation

Sampath Kumar et al. (2023). *Spatial transcriptomic maps of whole mouse
embryos reveal principles of neural tube patterning.* Nature Genetics.
Data: GEO GSE197353 / CZ CELLxGENE.

> Confirm the full citation and DOI against the publication record before use.
