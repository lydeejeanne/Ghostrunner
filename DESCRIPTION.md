# Repository description

**About (short, for the GitHub "About" box):**

Low-disk pipeline: NCBI SRR accessions to metagenome assemblies, MetaBAT2 bins and CheckM reports, with optional reference read removal.

**Suggested topics:**

`metagenomics` `bioinformatics` `sra` `metaspades` `metabat2` `checkm` `bowtie2` `host-removal` `pipeline` `python`

**Longer description:**

ghostrunner is a single-file Python pipeline that processes a list of NCBI SRA run accessions one at a time. Each run is downloaded, optionally depleted of reads that align to a reference genome (`--reference`), assembled with metaSPAdes, binned with MetaBAT2 and assessed with CheckM. Large intermediate files are cleaned up as each accession finishes, so it fits on machines with limited disk. It includes preflight checks, resumable runs and a combined `report.tsv`. Without `--reference`, all reads are assembled.
