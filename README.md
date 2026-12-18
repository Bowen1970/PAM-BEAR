# PAM-BEAR NGS Analysis

A GUI tool (tkinter) for amplicon NGS analysis around a CRISPR target site. It searches sequencing reads for two known flanking target sequences, extracts the **variable region** between them (e.g., the editing site / PAM-proximal region), quantifies each variant, and produces a filtered FASTA, a count table (CSV), and a sequence logo (PNG).

```
5' -- [upstream target] -- [variable region] -- [downstream target] -- 3'
```

## Features

- FASTQ and FASTA input, plain or gzip-compressed (`.fastq.gz`, `.fasta.gz`, ...)
- Paired-end (R1/R2) or single-end mode
- Automatic read pairing by ID (tolerates `/1`, `/2`, `_R1`, `_R2` suffixes), reverse complementation of R2 (with quality values), and overlap-aware merging
- Case-insensitive flanking-sequence search with variable-region extraction
- Variable-region length filtering and minimum-reads filtering
- 5'PAM / 3'PAM orientation handling (3'PAM reverse complements all extracted regions)
- Outputs: FASTA, per-sequence count CSV, sequence logo PNG

## Requirements

- Python 3.8+ with tkinter (included in the standard Windows Python installer)
- Third-party packages (see `requirements.txt`): numpy, pandas, python-dateutil, matplotlib, biopython, logomaker, weblogo

```bash
pip install -r requirements.txt
```

Alternatively, uncomment `create_venv()` at the bottom of the script to build a local `.venv` and install dependencies automatically (uses the Tsinghua PyPI mirror).

## Usage

```bash
python PAM-BEAR_NGS_analysis.py
```

### 1. Input Parameters

| Field | Description |
|---|---|
| Input file type | FASTQ or FASTA |
| Upstream file path | R1 reads (**required**) |
| Downstream file path | R2 reads (optional; leave empty for **single-end mode**) |

### 2. Target Sequence Settings

| Field | Description |
|---|---|
| Upstream sequence | Target sequence 5' of the variable region (**required**) |
| Downstream sequence | Target sequence 3' of the variable region (optional) |
| Length range | Accepted min-max length of the variable region |
| Min reads | Sequences observed fewer than N times are discarded (default: 50) |
| PAM orientation | 5'PAM (default) or 3'PAM; with 3'PAM all variable regions are reverse complemented before output |

### 3. Output Settings

| Field | Description |
|---|---|
| FASTA path | Filtered variable-region sequences (**required**) |
| Generate reverse complement sequences | Also writes the reverse complement of every variable region |
| WebLogo path | Sequence logo PNG (optional) |
| CSV stats path | Per-sequence count table (optional) |

### 4. Run

Click **Start Analysis**. Progress is shown in the status panel and detailed diagnostics are printed to the log, including how many reads contain the upstream target, the downstream target, or both — useful for troubleshooting failed matching.

## Processing Pipeline

1. Read input files (gzip supported).
2. Paired mode: pair R1/R2 by read ID, reverse complement R2 (quality values reversed in sync), trim the overlap between the R1 end and the R2 start, then merge. FASTA mode concatenates upstream + reverse-complemented downstream in file order.
3. Discard reads containing non-ACGT characters.
4. Locate flanking matches (case-insensitive regex); the variable region is the sequence between the two targets. In single-end mode, everything following the upstream match is taken as the variable region.
5. Filter by variable-region length, then by minimum read count.
6. If PAM orientation is 3'PAM, reverse complement all extracted regions.
7. Write FASTA / CSV / logo outputs.

## Output Formats

- **FASTA** — one record per occurrence, e.g. `>unique_seq_0_occurrence_1`; reverse complement entries carry a `_reverse_complement` suffix.
- **CSV** — columns: `Sequence`, `Reads`, `Percentage`.
- **PNG** — probability-based sequence logo (logomaker, 300 dpi, classic color scheme). All variable regions must share the same length for the logo, so set the length range to a single value (e.g., 10–10) when generating a logo.

## Notes

- Single-end mode: with no downstream file, only the upstream target is searched and the variable region extends to the end of the read.
- Only the variable region is written to the outputs; the flanking targets are not included.
- Non-ACGT bases in the logo input are replaced with `A` before matrix construction.
