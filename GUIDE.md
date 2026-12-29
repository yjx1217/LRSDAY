# LRSDAY Workflow Guide

Concise usage guide for the updated workflows in this checkout: **Module 01 (`hifiasm`)**, **Module 04 (CRAQ correction, rescaffolding, and centromere check)**, and **`aa.annotation` (integrated EviAnn annotation)**. For base installation, hardware requirements, and citations, see [README.md](README.md).

## Setup

Run [install_dependencies.sh](install_dependencies.sh) on x86-64 Linux to populate `build/` and `env.sh`, then copy `Project_Template` directly under the LRSDAY root so modules resolve `../../env.sh`:

```bash
cp -a "$LRSDAY_ROOT/Project_Template" "$LRSDAY_ROOT/project_new"
```

Prepare the raw and noncore-masked references with [Module 00](Project_Template/00.Reference_Genome/LRSDAY.00.Prepare_Sc_Reference_Genome.sh). Install `cd-hit` (or set `CDHIT_BIN`) if running multiple EviAnn rounds.

---

## 1. Module 01: `hifiasm` Assembly

[LRSDAY.01.Long-read-based_Genome_Assembly.sh](Project_Template/01.Long-read-based_Genome_Assembly/LRSDAY.01.Long-read-based_Genome_Assembly.sh) supports `hifiasm` (`0.25.0`, installed into `build/hifiasm_conda_env` and exported as `hifiasm_dir` in `env.sh`).

### Key settings

Edit the header of your project copy:

- `assembler="hifiasm"` (requires `canu_triobinning_mode="no"`).
- `long_reads_type`: `"pacbio-hifi"` (`-f0`), `"nanopore-hq"` or `"nanopore-corrected"` (`--ont -f0`), or `"nanopore-raw"` (warns and passes `--ont -f0`; intended for R10/Q20+ reads). `"pacbio-raw"` and `"pacbio-corrected"` are rejected.
- `ploidy`: `"haploid"` (default; passes `-l0` to disable `purge_dups`) or `"diploid"` (outputs primary plus `hap1`/`hap2` when non-empty haplotype GFAs are produced).
- `customized_hifiasm_parameters=""`: optional space-separated extra flags (e.g., `"--hom-cov 80"`).
- `hifiasm_auto_hom_cov_retry="yes"` and `hifiasm_hom_cov_retry_ratio="0.65"`: in diploid mode (unless `--hom-cov` is explicitly set), parses the run log via [parse_hifiasm_log.py](scripts/parse_hifiasm_log.py) and automatically retries with `--hom-cov <peak_hom>` if `purge_hom_cov < ratio * peak_hom`.

### Outputs

- `PREFIX.primary.fa` (symlinked as `PREFIX.assembly.raw.fa`), `PREFIX.assembly.raw.stats.txt`, and `PREFIX.hifiasm_stats.tsv`.
- In diploid mode (when phased GFAs are non-empty): `PREFIX.hap1.fa`, `PREFIX.hap2.fa`, and their `.stats.txt` files.
- `nucmer`/`delta-filter` run only when `vcf="yes"` or `dotplot="yes"`; `debug="no"` removes `${prefix}_hifiasm_out/*.bin`.

---

## 2. Module 04: Reads-Guided Correction & Rescaffolding

[LRSDAY.04.Reads-guided_Assembly_Correcting.sh](Project_Template/04.Reference-guided_Assembly_Scaffolding/LRSDAY.04.Reads-guided_Assembly_Correcting.sh) runs CRAQ error correction (`map-ont`) followed by reference-guided rescaffolding (RagTag by default), reference dotplot generation with centromere guides, and dotplot candidate calling.

### Usage

Run from `04.Reference-guided_Assembly_Scaffolding` (use `--help` for all flags):

```bash
# CRAQ correction + rescaffolding
bash LRSDAY.04.Reads-guided_Assembly_Correcting.sh PREFIX FASTQ_PREFIX [THREADS] [OUTDIR] [RUN_CRAQ]
bash LRSDAY.04.Reads-guided_Assembly_Correcting.sh SAMPLE READ_PREFIX 8 SAMPLE true

# Rescaffolding only (skips CRAQ and reads; keep FASTQ_PREFIX placeholder)
bash LRSDAY.04.Reads-guided_Assembly_Correcting.sh SAMPLE READ_PREFIX 8 SAMPLE false
```

- **Inputs**: `PREFIX.Final.fasta.raw.fa` in the Module 04 directory, and `READS_DIR/FASTQ_PREFIX.trimmed.fastq.gz` when `RUN_CRAQ=true` (`READS_DIR` defaults to `../00.Long_Reads/nanopore_basecalled_fast5_files`).
- **CRAQ Perl**: CRAQ uses the launcher and Perl selected during `install_dependencies.sh` (`CRAQ_PERL_BIN`).
- **Common overrides**: `SCAFFOLDER=ragtag|ragout` (default `ragtag`), `GAP_SIZE=5000`, `REF_GENOME_RAW`, `REF_GENOME_MASKED`, `REF_CENTROMERES_FASTA` (default `$LRSDAY_HOME/data/S288C.centromere.fa`; set `none` to disable centromere guides).

### Optional centromere-guided join check (`CEN_CORRECT=true`)

For S288C-based *S. cerevisiae* assemblies with RagTag, set `CEN_CORRECT=true` (default `false`):

```bash
CEN_CORRECT=true bash LRSDAY.04.Reads-guided_Assembly_Correcting.sh SAMPLE READ_PREFIX 8 SAMPLE true
```

- Runs `blastn -task blastn-short` (`data/S288C.centromere.fa`, E ≤ 1e-9, ≥90% query coverage, ≥85% identity) against the RagTag input and validates AGP components/gaps with [correct_centromere_scaffold_joins.py](scripts/correct_centromere_scaffold_joins.py).
- Splits only unambiguous two-component joins (one matching the scaffold chromosome, one naming an absent chromosome) by removing the intervening AGP gap while keeping component orientations and retaining unplaced records after `chrI`–`chrXVI`/`chrMT`.
- Inspect `PREFIX.cen_hits.tsv` and `PREFIX.cen_audit.tsv` in the printed `PREFIX.rescaffold.*` work directory and confirm split candidates with long reads and synteny before adopting.

### Published outputs

Replaced atomically in the Module 04 directory only after all steps succeed:

- `PREFIX.assembly.final.fa`
- `PREFIX.assembly.final.filter.pdf`
- `PREFIX.assembly.final.stats.txt`
- `PREFIX.assembly.final.dotplots_summary_table.tsv`

Intermediates (including `.reference_centromeres.tsv` and optional `cen_*` TSVs) stay in `PREFIX.rescaffold.*`.

---

## 3. Integrated Annotation (`aa.annotation`)

[LRSDAY.aa.annotation.sh](Project_Template/aa.annotation/LRSDAY.aa.annotation.sh) and its [Makefile](Project_Template/aa.annotation/Makefile) run LRSDAY stages 08–15 in one self-contained workflow on a reviewed assembly FASTA (from Module 04 or Module 07):

1. Centromere annotation (Exonerate).
2. 1–3 rounds of EviAnn Case 2 nuclear gene annotation + tRNAscan-SE, pseudogene labeling, and PoFF prep (`EVIANN_ROUNDS=1` default; rounds 2–3 reuse the preceding round's `.PoFF.ffn` and CD-HIT-clustered full `.pep.fa` + bundled proteome DB).
3. Mitochondrial annotation (MFAnnot + tRNAscan-SE, when enabled and contigs match `CHRMT_TAG`).
4. TE (RepeatMasker/REannotate), X-element (HMMER), and Y′-element (BLAT) annotation.
5. SGD orthology mapping (ProteinOrtho/PoFF).
6. Whole-assembly and per-compartment GFF3/CDS/protein export via [integrate_annotation_gff3.py](scripts/integrate_annotation_gff3.py), preserving EviAnn pseudogenes, tRNAs, and Y′ query-cluster labels.

### Usage

Run from `aa.annotation/` in your copied project (prefix must match `^[A-Za-z0-9_][A-Za-z0-9_.]*$`; run `make help` or `bash LRSDAY.aa.annotation.sh --help` for full options):

```bash
# Single sample (preview with -n, then remove -n to run)
make -n run PREFIX=SAMPLE \
    ASSEMBLY=../04.Reference-guided_Assembly_Scaffolding/SAMPLE.assembly.final.fa THREADS=8
make run PREFIX=SAMPLE \
    ASSEMBLY=../04.Reference-guided_Assembly_Scaffolding/SAMPLE.assembly.final.fa THREADS=8

# Multi-round EviAnn (2 or 3 rounds)
make run PREFIX=SAMPLE \
    ASSEMBLY=../04.Reference-guided_Assembly_Scaffolding/SAMPLE.assembly.final.fa EVIANN_ROUNDS=2

# Batch run from a headerless TSV (unique prefixes in column 1, no blank lines)
make -j2 -k all TABLE=/absolute/path/prefixes.tsv ROWS=1,2 THREADS=8

# Direct Bash invocation
bash LRSDAY.aa.annotation.sh SAMPLE /absolute/path/SAMPLE.assembly.final.fa chrMT 8 1
```

### Key configuration

| Variable | Default | Notes |
| --- | --- | --- |
| `THREADS` | `8` | Threads per sample (`make -jN` runs `N × THREADS`) |
| `EVIANN_ROUNDS` | `1` | `1`, `2`, or `3` (`CDHIT_BIN=cd-hit`, `CDHIT_MEMORY_MB=16000` for >1) |
| `CHRMT_TAG` | `chrMT` | Semicolon-separated mitochondrial contig names |
| `INCLUDE_MITO` | `yes` | `no` skips mitochondrial gene annotation |
| `MITO_GENETIC_CODE` | `3` | Mitochondrial translation table |
| `PROTEINORTHO_SEARCH` | `diamond` | `diamond` or `blastp` |
| `ASSEMBLY_DIR` | `../04.Reference-guided_Assembly_Scaffolding` | Batch input directory (`PREFIX.assembly.final.fa`) |
| `OUTPUT_DIR` / `LOG_DIR` | Module dir / `OUTPUT_DIR/logs` (Make) | Direct Bash defaults `LOG_DIR` to `OUTPUT_DIR` |
| `RESUME` | `yes` | Make only; skips up-to-date `.annotation.done` samples (`no` forces rerun) |

Reference overrides (`CENTROMERE_QUERY`, `TRANSCRIPT_EVIDENCE`, `PROTEIN_EVIDENCE`, `TE_LIBRARY`, `LTR_LIBRARY`, `X_HMM_QUERY`, `Y_QUERY`, `REF_POFF_FAA`, `REF_POFF_GFF`) default to `$LRSDAY_HOME/data/`.

### Outputs, cleanup, and Perl

- **Retained outputs**: `PREFIX.annotation.gff3`, `PREFIX.assembly.chrMT.list`, module-15 tidy nuclear outputs (`PREFIX.nuclear_genome.tidy.{fa,gff3,cds.fa,trimmed_cds.fa,pep.fa,trimmed_cds.log,manual_check.list}`), matching `PREFIX.mitochondrial_genome.tidy.*` files when present, and logs/markers (`PREFIX.annotation.log`, Make `.annotation.done`, and `.annotation.error` on failure).
- **Isolation & retries**: Each run executes in `.PREFIX.aa.annotation.work.XXXXXX` under a per-prefix lock, validates and publishes outputs atomically, removes its own and prior failed work directories for that prefix on success, and preserves prior outputs and diagnostic work on failure.
- **Perl**: `aa.annotation` uses `perl` from `PATH` after sourcing `env.sh` (ignoring `PERL_BIN`) and checks `Config`, `Encode`, and `Getopt::Long` before starting so XS ABI mismatches fail cleanly without overwriting prior results.

---

## Deploying to Existing Installations

Copy updated module scripts into existing project copies and deploy their shared helpers into `$LRSDAY_HOME/scripts/`:

- **Module 01 (`hifiasm`)**: `LRSDAY.01.Long-read-based_Genome_Assembly.sh`, `scripts/parse_hifiasm_log.py`, and `hifiasm_dir` in `env.sh`.
- **Module 04**: `LRSDAY.04.Reads-guided_Assembly_Correcting.sh`, `scripts/fine_tune_gnuplot.pl`, `scripts/summarize_dotplot_delta.py`, and `scripts/correct_centromere_scaffold_joins.py`.
- **`aa.annotation`**: `LRSDAY.aa.annotation.sh`, `Makefile`, `scripts/run_eviann_case2.sh`, `scripts/eviann_perl_env.sh`, and `scripts/integrate_annotation_gff3.py`.
