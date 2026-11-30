# KOBE: Kit for orthology-based editing analysis – 8 modules in 1

A portable command-line toolkit for RNA-editing analysis. The package preserves the existing module workflows and exposes them through one dispatcher plus direct command aliases.

## Installation

Requirements on the host:

- Linux
- Bash (5.1 or later; required by `find_back`)
- Apptainer (or a compatible Singularity installation)
- Python 3 for launchers that inspect sample tables and paths
- `flock` for output-directory locking in `base_extract` and `find_back`

Optional:

- `findmnt` for automatic filesystem mount-point detection when configuring Apptainer binds. If unavailable, launchers fall back to binding the relevant input directory or file parent.

Unpack the archive to a stable location, then install the command links:

```bash
unzip KOBE_v1.0.0.zip -d "$HOME/software"
bash "$HOME/software/KOBE/install.sh"
```

The installer places command links in `~/.local/bin`. If that directory is not already in `PATH`, add this single line to `~/.bashrc`:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

Then run `source ~/.bashrc` or open a new shell.

You can also use the dispatcher without installing command aliases:

```bash
/path/to/KOBE/bin/KOBE --help
/path/to/KOBE/bin/KOBE base_extract --help
```

## Container image

The Apptainer SIF image is not bundled. Supply it either through `--sif FILE` where supported or by setting:

```bash
export RNA_EDITING_SIF="/path/to/rna_editing.sif"
```

## Available commands

Run `COMMAND --help` for the full options of each command.

| Command | Function |
|---|---|
| `snpeff_build` | Build a species-specific SnpEff database |
| `denovo_detect_map` | QC and map DNA/RNA sequencing data |
| `denovo_detect_anno` | VCF processing, SnpEff annotation, candidate filtering and final export |
| `base_extract` | Extract genomic base counts for known sites |
| `pairwise_tests` | Pairwise differential RNA-editing analysis |
| `ortho_edit` | Orthologous editing-site identification and cross-species mapping |
| `conserve_plot` | Conserved editing-site sequence extraction, filtering, plotting and coordinate export |
| `find_back` | Recover orthologous RNA-editing sites from RNA-only samples |
| `add_new_site` | Add newly recovered sites to the annotated table |
| `find_back_plot` | Plot conserved sites after adding recovered sites |
| `add_cds_sites_genomic_coordinates` | Convert CDS coordinates to genomic coordinates |
| `extract_cds_candidate_sites` | Format de novo editing sites for orthology input |
| `extract_longest_cds` | Extract the longest CDS transcript per gene |
| `genome_site_cds_position` | Map genomic candidate sites to CDS coordinates |
| `prepare_snpeff_gtf` | Prepare representative GTF and genome link for SnpEff |
| `supported_sites_to_editing_counts` | Convert supported-site tables to sample-level A/G count matrices |

## Input paths and Apptainer binds

The launchers automatically bind declared input and output paths, sample-table FASTQ/reference paths, and resolved symlink targets where needed.

Use repeatable `--bind` options for additional paths that cannot be discovered from command-line arguments or sample tables. The accepted `--bind` syntax varies by command; consult `COMMAND --help` for details.

## Documentation

- [Main README](../README.md): Software overview, installation, and Quick Start.
- [User Manual](../docs/KOBE_User_Manual.md): Detailed command usage, parameters, input/output formats, and workflows.
- [CHANGELOG](CHANGELOG.md): Version history and release updates.
- [PATH_AUDIT](PATH_AUDIT.md): Installation/data path isolation policy and verification records.
