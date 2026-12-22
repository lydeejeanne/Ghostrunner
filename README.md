# Ghostrunner
A low-disk pipeline that takes a list of NCBI SRA run accessions (SRR IDs) and, for each one, downloads the reads, assembles a metagenome, bins it into draft genomes, and scores the bins. Large intermediates live in a scratch directory and are deleted as soon as they are no longer needed, so many runs can be processed on a machine with limited storage.

## What it does

For every accession in your list:

1. **Download**: `prefetch` + `fasterq-dump`, then compress with `pigz`
2. **Assemble**: `metaspades.py` (paired-end if `_1`/`_2` files exist, otherwise single-end)
3. **Depth**: build a `bowtie2` index of the contigs, map the reads back, sort with `samtools`, and compute depths with `jgi_summarize_bam_contig_depths`
4. **Bin**: `metabat2`
5. **Quality**: `checkm lineage_wf` and `checkm qa`
6. **Report**: one row per bin in `report.tsv` (completeness, contamination, genome size, GC, N50, and more)

Bins are kept in `OUT/metabat2_bins/<SRR>/`. Everything else for that accession is removed from scratch when it finishes (use `--debug-keep-scratch` to keep it).

## Requirements

Python 3.9+ (standard library only) and these tools on your `PATH`:

`prefetch`, `fasterq-dump` (SRA Toolkit), `pigz`, `metaspades.py`, `bowtie2`, `bowtie2-build`, `samtools`, `jgi_summarize_bam_contig_depths`, `metabat2`, `checkm`, `prodigal`, `hmmsearch`, `pplacer`

An example conda environment is in `environment.yml`:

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

Run:

```bash
python3 ghostrunner.py \
  --srr-list srr.txt \
  --out results \
  --scratch /fast/scratch \
  --checkm-data /path/to/checkm_data \
  --threads 16
```

### Options

| Option | Description |
| --- | --- |
| `--srr-list` | Text file with one SRR accession per line (required) |
| `--out` | Output directory (required) |
| `--scratch` | Scratch directory for bulky intermediates (required) |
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

Before processing, ghostrunner confirms each tool actually starts (not just that it exists), checks the CheckM data directory, confirms that the output and scratch directories are writable with enough free space, and tests the connection to NCBI.

## Output

- `report.tsv`: one row per bin, or one row for a failed accession with `failure_reason` filled in
- `metabat2_bins/<SRR>/`: the MetaBAT2 bins

Re-running the same command resumes: accessions already marked `completed` are skipped unless `--force` is given.

## Exit codes

`0` success, `1` unexpected error, `2` configuration or preflight problem.
