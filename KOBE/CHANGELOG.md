
# Changelog

## 1.0.0 — Initial Release

- First public release of KOBE, a unified command-line toolkit for A-to-I RNA editing analysis.
- Provides a portable command dispatcher and installer for the included analysis modules.
- Supports de novo A-to-I RNA editing site detection, annotation, differential analysis, and orthology-based cross-species comparison and site recovery.
- Includes BAM validation and reuse in `base_extract`, Picard duplicate removal in `find_back`, and retention of clean FASTQ files for subsequent recovery.
- Supports optional species-specific GTF files in `find_back`; CDS-level site recovery remains available when a GTF is not provided, while genomic-coordinate mapping is skipped.
