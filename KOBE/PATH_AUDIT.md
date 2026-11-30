# KOBE v1.0.0 Portability and Path Isolation Audit

## Policy

The KOBE installation directory is used only to locate KOBE-owned executables, launchers, Snakefiles, helper scripts, and bundled software resources. It must not be used to infer a user's project directory, input-data location, or output location.

All project input and output paths must be explicitly supplied through command-line options or user-provided sample manifests. Relative FASTQ paths in sample manifests are resolved relative to the manifest file itself.

Use `--bind`  to make required host paths accessible inside the Apptainer container.

Internal workflow subdirectories may be created only beneath an explicitly supplied output/work directory.

## Module audit

| Module/command | User-supplied project inputs | User-supplied output/work root | Conditional requirements |
|---|---|---|---|
| `base_extract` | `--sample-table`, `--gtf-dir`, `--site-dir`; FASTQ and genome paths in the sample table | `--out-dir` | GTF is required for STAR genome-index generation. `--force_reditool` validates/reuses only final in-workdir Picard BAMs. |
| `find_back` | `--sample_table`, `--cds_pos_dir`, optional repeatable `--gtf species=FILE`, `--edit_txt_dir`, `--candi_dir`; FASTQ and reference paths in the sample table | `--out_dir` | GTF is optional and species-specific. Missing GTF skips only genomic-coordinate mapping. |
| `denovo_detect_map` | `--samples`, `--ref-dir`; FASTQ paths in the sample table | `--out-dir` | All listed paths are required. |
| `denovo_detect_anno` | `--samples`, Module 01 result root via `--work-dir` | `--work-dir` | `--snpeff-dir` is required when SnpEff annotation is needed. |
| `snpeff_build` | `--gtf`, `--genome` | `--outdir` | All listed paths are required. |
| `ortho_edit` | `--cds_dir`, `--edit_txt_dir` | `--work_dir` | All listed paths are required. |
| `conserve_plot` | `--annotated`, `--cds_dir`, optional repeatable `--gtf` | `--outdir` | Required paths are validated by the launcher. |
| `add_new_site` | `--annotated`, one or more `--sites` | `--outdir` | All listed paths are required. |
| `find_back_plot` | `--annotated`, `--cds_dir` | `--outdir` | All listed paths are required. |
| `pairwise_tests` | `--input`, group/comparison definitions | `--outdir` | Input and output paths are required. |
| `add_*` utilities | Required `--input`, `--gtf`, `--genome`, `--sites`, or `--reference_dir`, as appropriate | Required `--output`, `--outdir`, `--output_dir`, or `--work_dir` | Project paths are required by the corresponding argument parsers. |

## Verification performed

- Bash syntax validation of 29 shell entry points and helper scripts.
- Python syntax compilation of 36 Python source files.
- `find_back` GTF mapper smoke test: species with a supplied GTF receive genomic coordinates, while species without a GTF retain CDS-level recovery.
- BAM validation tests for `find_back` and `base_extract`, covering BAM/index integrity and reference dictionary compatibility.
- Host-launcher smoke tests using a stub Apptainer executable, covering `find_back` with and without GTF arguments and `base_extract --force_reditool` with empty FASTQ fields.
- Output-directory lock cleanup verified after normal and catchable launcher exits.
- CLI help checks for key module options and defaults; the six add utilities display help without requiring SIF configuration or Apptainer.

These checks validate syntax, helper behavior, and selected path and validation logic. They do not replace end-to-end testing with the target Apptainer SIF and real project datasets. Snakemake was not installed in the build environment, so the modified Snakefile was not executed against the target SIF.
