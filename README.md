# ghostrunner

A low-disk pipeline that takes a list of NCBI SRA run accessions (SRR IDs) and, for each one, downloads the reads, assembles a metagenome, bins it into draft genomes, and scores the bins. Large intermediates live in a scratch directory and are deleted as soon as they are no longer needed, so many runs can be processed on a machine with limited storage.

Optionally, reads that align to a reference genome (for example a host genome) can be removed before assembly.

## What it does

For every accession in your list:

1. **Download**: `prefetch` + `fasterq-dump`, then compress with `pigz`
2. **Remove reference reads (optional)**: if `--reference` is given, align the reads with `bowtie2` and keep only the reads that do not align. Skipped entirely when `--reference` is not given
3. **Assemble**: `metaspades.py` (paired-end if `_1`/`_2` files exist, otherwise single-end), using the filtered reads if step 2 ran
4. **Depth**: build a `bowtie2` index of the contigs, map the reads back, sort with `samtools`, and compute depths with `jgi_summarize_bam_contig_depths`
5. **Bin**: `metabat2`
6. **Quality**: `checkm lineage_wf` and `checkm qa`
7. **Report**: one row per bin in `report.tsv` (completeness, contamination, genome size, GC, N50, and more)

Bins are kept in `OUT/metabat2_bins/<SRR>/`. Everything else for that accession is removed from scratch when it finishes (use `--debug-keep-scratch` to keep it).

## Requirements

Python 3.9+ (standard library only) and these tools on your `PATH`:

`prefetch`, `fasterq-dump` (SRA Toolkit), `pigz`, `metaspades.py`, `bowtie2`, `bowtie2-build`, `samtools`, `jgi_summarize_bam_contig_depths`, `metabat2`, `checkm`, `prodigal`, `hmmsearch`, `pplacer`

The optional reference step needs no extra tools; it uses `bowtie2` and `samtools`, which are already required. An example conda environment is in `environment.yml`:

```bash
conda env create -f environment.yml
conda activate ghostrunner
```

CheckM also needs its reference data downloaded once and registered (`checkm data setRoot <dir>`), or pointed to with `--checkm-data`.

## Usage

Make a text file with one accession per line (blank lines and `#` comments are ignored):

```
SRR000001
SRR000002  # comment
```

### Basic run (assemble all reads)

```bash
python3 ghostrunner.py \
  --srr-list srr.txt \
  --out results \
  --scratch /fast/scratch \
  --checkm-data /path/to/checkm_data \
  --threads 16
```

### With optional reference read removal

Add `--reference` to discard reads that align to a reference genome before assembly:

```bash
python3 ghostrunner.py \
  --srr-list srr.txt \
  --out results \
  --scratch /fast/scratch \
  --checkm-data /path/to/checkm_data \
  --reference host_genome.fa \
  --threads 16
```

`--reference` accepts either:

- a **FASTA file** (plain or `.gz`): the bowtie2 index is built once into `OUT/host_index/` and reused on later runs, and is rebuilt if the FASTA is newer than the index
- an existing **bowtie2 index prefix**: used as is

Details of the removal step:

- Reads are aligned with `bowtie2 --very-sensitive`; only unaligned reads are kept
- Paired-end: a pair is dropped if either mate aligns to the reference
- Single-end: reads that align are dropped
- The raw reads are deleted as soon as filtering succeeds, to save disk space
- If every read aligns, that accession fails with a clear error rather than passing empty input to the assembler
- `report.tsv` gets a `host_aligned_pct` column with the percent of reads that aligned (blank when `--reference` is not used)

### Options

| Option | Description |
| --- | --- |
| `--srr-list` | Text file with one SRR accession per line (required) |
| `--out` | Output directory (required) |
| `--scratch` | Scratch directory for bulky intermediates (required) |
| `--reference` | **Optional.** FASTA or bowtie2 index prefix; reads that align are removed before assembly |
| `--checkm-data` | CheckM data directory; sets `CHECKM_DATA_PATH` |
| `--threads` | Threads per tool (default 8) |
| `--min-free-gb` | Minimum free scratch space before each accession (default 10) |
| `--max-prefetch-size` | Passed to `prefetch --max-size` (default 100G) |
| `--force` | Reprocess accessions already marked completed in `report.tsv` |
| `--stop-on-error` | Stop at the first failed accession instead of continuing |
| `--debug-keep-scratch` | Keep per-accession scratch files |
| `--dry-run` | Print the commands without running the bioinformatics tools |
| `--skip-preflight` | Only check that tools exist on `PATH` |
| `--preflight-only` | Run all environment checks, even with `--dry-run`, then exit |

### Preflight checks

Before processing, ghostrunner confirms each tool actually starts (not just that it exists), checks the CheckM data directory, confirms that the output and scratch directories are writable with enough free space, and tests the connection to NCBI. If `--reference` is given, it also confirms the reference exists.

## Output

- `report.tsv`: one row per bin, or one row for a failed accession with `failure_reason` filled in
- `metabat2_bins/<SRR>/`: the MetaBAT2 bins
- `host_index/`: the reference index (only when `--reference` is a FASTA)

Re-running the same command resumes: accessions already marked `completed` are skipped unless `--force` is given.

## Exit codes

`0` success, `1` unexpected error, `2` configuration or preflight problem.
