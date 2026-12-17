# OnMet

This repository preserves the available OnMet analysis scripts and R session histories. The archive covers the 1,320-driver-gene catalog and its associated analyses.

[Browse the code](raw_code/)

| Directory | Contents |
| --- | --- |
| [Driver genes](raw_code/driver_genes/ICGC/) | ICGC comparison script and session history, including KEGG pathway selection |
| [Pathways](raw_code/pathways/custom_gene_query/) | Custom gene query example |
| [miRNA](raw_code/miRNA/) | Archived miRCancer batch processing commands |
| [Metabolites](raw_code/metabolites/) | Lung cancer plotting code, R history, and a separate exploratory KEGG script |
| [Single cell](raw_code/single_cell/) | Scoring entry point, scMetabolismplus source files, and a separate snapshot of installed functions |
| [Reconstruction](raw_code/reconstruction/) | Later reconstruction of gene enrichment and miRNA annotation by the project team |

## Scope and use

The scripts require external input files and R packages. The archive contains code only. The original scripts for some preprocessing steps, including single-cell QC and initial target prediction filtering, are unavailable. The session histories contain interactive commands and exploratory attempts. Review each history before using individual commands.

- **Gene and miRNA tables** — The reconstruction script documents its three input modes. Check its configuration before running it. The historical comparison script also references intermediate data files.
- **Metabolites** — The project used MBROLE 3.0 for metabolite enrichment. The plotting code reads exported results. The exploratory KEGG script records a separate approach.
- **Single cell** — Scoring starts from annotated Seurat objects. It requires the scMetabolismplus installation and cancer-specific GMT files. The source excerpts and installed functions are preserved separately.

Personal and machine-specific absolute paths in the archived copies have been replaced with relative paths. Some filenames have been translated for navigation. Use a separate working directory and check file writes before executing scripts. The collection has not been tested as an end-to-end pipeline.
