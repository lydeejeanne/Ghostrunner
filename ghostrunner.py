#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import logging
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


REQUIRED_TOOLS = [
    "prefetch",
    "fasterq-dump",
    "pigz",
    "metaspades.py",
    "bowtie2-build",
    "bowtie2",
    "samtools",
    "jgi_summarize_bam_contig_depths",
    "metabat2",
    "checkm",
    # CheckM shells out to these; without them it fails after assembly and binning.
    "prodigal",
    "hmmsearch",
    "pplacer",
]

# Command used to confirm each tool actually starts, not merely exists on PATH.
# Exit codes are deliberately not trusted: several of these exit non-zero from --help.
TOOL_PROBES: dict[str, list[str]] = {
    "prefetch": ["prefetch", "--version"],
    "fasterq-dump": ["fasterq-dump", "--version"],
    "pigz": ["pigz", "--version"],
    "metaspades.py": ["metaspades.py", "--version"],
    "bowtie2-build": ["bowtie2-build", "--version"],
    "bowtie2": ["bowtie2", "--version"],
    "samtools": ["samtools", "--version"],
    "jgi_summarize_bam_contig_depths": ["jgi_summarize_bam_contig_depths", "--help"],
    "metabat2": ["metabat2", "--help"],
    "checkm": ["checkm", "-h"],  # also exercises CheckM's Python imports
    "prodigal": ["prodigal", "-v"],
    "hmmsearch": ["hmmsearch", "-h"],
    "pplacer": ["pplacer", "--version"],
}
BROKEN_OUTPUT_MARKERS = (
    "error while loading shared libraries",
    "cannot open shared object file",
    "traceback (most recent call last)",
    "modulenotfounderror",
    "importerror",
    "glibc_",
)
PROBE_TIMEOUT_S = 60
NCBI_HOST = "www.ncbi.nlm.nih.gov"
CHECKM_DATA_SUBDIRS = ("hmms", "genome_tree")


class PipelineError(RuntimeError):
    pass


@dataclass
class PipelineConfig:
    srr_list: Path
    out: Path
    scratch: Path
    checkm_data: Path | None = None
    reference: Path | None = None
    threads: int = 8
    min_free_gb: float = 10.0
    max_prefetch_size: str = "100G"
    force: bool = False
    stop_on_error: bool = False
    debug_keep_scratch: bool = False
    dry_run: bool = False
    skip_preflight: bool = False
    preflight_only: bool = False


@dataclass
class ReportRow:
    srr: str
    status: str
    bin_name: str = ""
    marker_lineage: str = ""
    lineage_uid: str = ""
    genomes: str = ""
    markers: str = ""
    marker_sets: str = ""
    completeness: str = ""
    contamination: str = ""
    strain_heterogeneity: str = ""
    genome_size_bp: str = ""
    gc_percent: str = ""
    n50: str = ""
    coding_density: str = ""
    predicted_genes: str = ""
    metabat2_bin_path: str = ""
    contig_count: int = 0
    assembly_bp: int = 0
    bin_count: int = 0
    host_aligned_pct: str = ""
    failure_reason: str = ""

    def as_row(self) -> dict[str, str | int]:
        return {
            "srr": self.srr,
            "status": self.status,
            "bin_name": self.bin_name,
            "marker_lineage": self.marker_lineage,
            "lineage_uid": self.lineage_uid,
            "genomes": self.genomes,
            "markers": self.markers,
            "marker_sets": self.marker_sets,
            "completeness": self.completeness,
            "contamination": self.contamination,
            "strain_heterogeneity": self.strain_heterogeneity,
            "genome_size_bp": self.genome_size_bp,
            "gc_percent": self.gc_percent,
            "n50": self.n50,
            "coding_density": self.coding_density,
            "predicted_genes": self.predicted_genes,
            "metabat2_bin_path": self.metabat2_bin_path,
            "contig_count": self.contig_count,
            "assembly_bp": self.assembly_bp,
            "bin_count": self.bin_count,
            "host_aligned_pct": self.host_aligned_pct,
            "failure_reason": self.failure_reason,
        }


class CommandRunner:
    def __init__(self, dry_run: bool, logger: logging.Logger, env: dict[str, str] | None = None):
        self.dry_run = dry_run
        self.logger = logger
        self.env = env

    def run(self, cmd: Sequence[str]) -> None:
        rendered = " ".join(str(part) for part in cmd)
        self.logger.info("RUN %s", rendered)
        if not self.dry_run:
            subprocess.run(cmd, check=True, env=self.env)

    def run_bowtie_sort(self, bowtie_cmd: Sequence[str], sort_cmd: Sequence[str]) -> None:
        rendered = " ".join(str(part) for part in bowtie_cmd)
        rendered += " | " + " ".join(str(part) for part in sort_cmd)
        self.logger.info("RUN %s", rendered)
        if self.dry_run:
            return
        with subprocess.Popen(bowtie_cmd, stdout=subprocess.PIPE, env=self.env) as bowtie:
            assert bowtie.stdout is not None
            sort = subprocess.run(sort_cmd, stdin=bowtie.stdout, check=False, env=self.env)
            bowtie.stdout.close()
            bowtie_code = bowtie.wait()
        if bowtie_code != 0 or sort.returncode != 0:
            raise subprocess.CalledProcessError(bowtie_code or sort.returncode, rendered)

    def run_pipeline(self, cmds: Sequence[Sequence[str]], first_stderr: Path | None = None) -> None:
        """Run cmds[0] | cmds[1] | ... and fail if ANY stage fails.

        first_stderr: optional file that receives the first command's stderr
        (used to capture bowtie2's alignment summary).
        """
        rendered = " | ".join(" ".join(str(part) for part in cmd) for cmd in cmds)
        self.logger.info("RUN %s", rendered)
        if self.dry_run:
            return
        procs: list[subprocess.Popen] = []
        err_handle = first_stderr.open("w") if first_stderr else None
        try:
            prev: subprocess.Popen | None = None
            for i, cmd in enumerate(cmds):
                last = i == len(cmds) - 1
                proc = subprocess.Popen(
                    list(cmd),
                    stdin=prev.stdout if prev else None,
                    stdout=None if last else subprocess.PIPE,
                    stderr=err_handle if i == 0 else None,
                    env=self.env,
                )
                if prev and prev.stdout:
                    prev.stdout.close()  # let upstream get SIGPIPE if downstream dies
                procs.append(proc)
                prev = proc
            codes = [proc.wait() for proc in procs]
        except BaseException:
            for proc in procs:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
            raise
        finally:
            if err_handle:
                err_handle.close()
        failed = next((code for code in codes if code != 0), 0)
        if failed:
            raise subprocess.CalledProcessError(failed, rendered)


def parse_srr_list(path: Path) -> list[str]:
    accessions: list[str] = []
    seen: set[str] = set()
    for raw_line in path.read_text().splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        accession = line.split("#", 1)[0].strip()
        if accession and accession not in seen:
            accessions.append(accession)
            seen.add(accession)
    return accessions


def build_env(config: PipelineConfig) -> dict[str, str]:
    env = os.environ.copy()
    if config.checkm_data:
        env["CHECKM_DATA_PATH"] = str(config.checkm_data)
    return env


def _output_lines(text: str) -> list[str]:
    return [line.strip() for line in text.splitlines() if line.strip()]


def probe_tool(tool: str, env: dict[str, str]) -> tuple[bool, str]:
    """Run the tool's probe command. Returns (ok, version line or failure detail)."""
    cmd = TOOL_PROBES.get(tool, [tool, "--version"])
    rendered = " ".join(cmd)
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            errors="replace",
            timeout=PROBE_TIMEOUT_S,
            env=env,
            stdin=subprocess.DEVNULL,
        )
    except subprocess.TimeoutExpired:
        return False, f"`{rendered}` timed out after {PROBE_TIMEOUT_S}s"
    except OSError as exc:
        return False, f"`{rendered}` could not be executed: {exc}"
    lines = _output_lines((proc.stdout or "") + "\n" + (proc.stderr or ""))
    lowered = "\n".join(lines).lower()
    if proc.returncode in (126, 127) or any(marker in lowered for marker in BROKEN_OUTPUT_MARKERS):
        reason = lines[-1] if lines else f"exit code {proc.returncode}"
        return False, f"`{rendered}` failed: {reason[:200]}"
    return True, (lines[0][:100] if lines else "ok")


def check_checkm_data(config: PipelineConfig) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []
    data = config.checkm_data
    if data is None and os.environ.get("CHECKM_DATA_PATH"):
        data = Path(os.environ["CHECKM_DATA_PATH"])
    if data is None:
        warnings.append(
            "CheckM data root not given (--checkm-data or CHECKM_DATA_PATH); "
            "cannot verify reference data was set up with `checkm data setRoot`"
        )
        return errors, warnings
    missing = [name for name in CHECKM_DATA_SUBDIRS if not (data / name).is_dir()]
    if missing:
        errors.append(
            f"CheckM data directory {data} looks incomplete (missing: {', '.join(missing)})"
        )
    return errors, warnings


def check_writable(path: Path, label: str) -> str | None:
    try:
        path.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path, prefix=".ghostrunner-preflight-"):
            pass
    except OSError as exc:
        return f"{label} directory is not writable: {path} ({exc})"
    return None


def check_ncbi_reachable() -> str | None:
    try:
        with socket.create_connection((NCBI_HOST, 443), timeout=10):
            pass
    except OSError as exc:
        return f"Could not open a connection to {NCBI_HOST}:443 ({exc}); prefetch may fail"
    return None


def preflight_logger() -> logging.Logger:
    logger = logging.getLogger("ghostrunner.preflight")
    if not logger.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
        logger.addHandler(handler)
        logger.propagate = False
    logger.setLevel(logging.INFO)
    return logger


def validate_environment(config: PipelineConfig) -> None:
    if not config.srr_list.exists():
        raise PipelineError(f"SRR list not found: {config.srr_list}")
    if config.checkm_data and not config.checkm_data.exists():
        raise PipelineError(f"CheckM data directory not found: {config.checkm_data}")
    if config.reference and not config.reference.is_file() and bowtie2_index_file(config.reference) is None:
        raise PipelineError(
            f"Reference not found: {config.reference} (give a FASTA file or a complete bowtie2 index prefix)"
        )
    if config.threads < 1:
        raise PipelineError("--threads must be at least 1")
    if config.dry_run and not config.preflight_only:
        return
    errors: list[str] = []
    missing = [tool for tool in REQUIRED_TOOLS if shutil.which(tool) is None]
    if missing:
        errors.append("Missing required tools on PATH: " + ", ".join(missing))
    if config.skip_preflight and not config.preflight_only:
        if errors:
            raise PipelineError("Preflight failed:\n  - " + "\n  - ".join(errors))
        return

    logger = preflight_logger()
    env = build_env(config)
    for tool in REQUIRED_TOOLS:
        if tool in missing:
            continue
        ok, detail = probe_tool(tool, env)
        if ok:
            logger.info("OK   %s: %s", tool, detail)
        else:
            errors.append(f"{tool}: {detail}")

    data_errors, data_warnings = check_checkm_data(config)
    errors.extend(data_errors)
    for warning in data_warnings:
        logger.warning(warning)

    for path, label in ((config.out, "Output"), (config.scratch, "Scratch")):
        problem = check_writable(path, label)
        if problem:
            errors.append(problem)
    if not any("Scratch" in e for e in errors):
        try:
            ensure_free_space(config.scratch, config.min_free_gb)
        except PipelineError as exc:
            errors.append(str(exc))

    network_problem = check_ncbi_reachable()
    if network_problem:
        logger.warning(network_problem)

    if errors:
        raise PipelineError("Preflight failed:\n  - " + "\n  - ".join(errors))
    logger.info("Preflight checks passed")


def bowtie2_index_file(prefix: Path) -> Path | None:
    """Return a file proving `prefix` is a COMPLETE bowtie2 index (rev.2 is written last), else None."""
    for suffix in (".rev.2.bt2", ".rev.2.bt2l"):
        candidate = Path(str(prefix) + suffix)
        if candidate.exists():
            return candidate
    return None


def ensure_free_space(path: Path, min_free_gb: float) -> None:
    path.mkdir(parents=True, exist_ok=True)
    free_gb = shutil.disk_usage(path).free / (1024**3)
    if free_gb < min_free_gb:
        raise PipelineError(f"Only {free_gb:.1f} GB free at {path}; need {min_free_gb:.1f} GB")


def setup_logger(log_path: Path) -> logging.Logger:
    logger = logging.getLogger(f"ghostrunner.{log_path.parent.name}")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    stream = logging.StreamHandler()
    stream.setFormatter(formatter)
    file_handler = logging.FileHandler(log_path)
    file_handler.setFormatter(formatter)
    logger.addHandler(stream)
    logger.addHandler(file_handler)
    logger.propagate = False
    return logger


def load_report_rows(path: Path) -> list[ReportRow]:
    if not path.exists():
        return []
    rows: list[ReportRow] = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows.append(
                ReportRow(
                    srr=row.get("srr", ""),
                    status=row.get("status", ""),
                    bin_name=row.get("bin_name", ""),
                    marker_lineage=row.get("marker_lineage", ""),
                    lineage_uid=row.get("lineage_uid", ""),
                    genomes=row.get("genomes", ""),
                    markers=row.get("markers", ""),
                    marker_sets=row.get("marker_sets", ""),
                    completeness=row.get("completeness", ""),
                    contamination=row.get("contamination", ""),
                    strain_heterogeneity=row.get("strain_heterogeneity", ""),
                    genome_size_bp=row.get("genome_size_bp", ""),
                    gc_percent=row.get("gc_percent", ""),
                    n50=row.get("n50", ""),
                    coding_density=row.get("coding_density", ""),
                    predicted_genes=row.get("predicted_genes", ""),
                    metabat2_bin_path=row.get("metabat2_bin_path", ""),
                    contig_count=int(row.get("contig_count") or 0),
                    assembly_bp=int(row.get("assembly_bp") or 0),
                    bin_count=int(row.get("bin_count") or 0),
                    host_aligned_pct=row.get("host_aligned_pct", ""),
                    failure_reason=row.get("failure_reason", ""),
                )
            )
    return rows


def write_report(out_dir: Path, rows: list[ReportRow]) -> None:
    fieldnames = list(ReportRow("SRR", "status").as_row().keys())
    with (out_dir / "report.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row.as_row())


def detect_fastqs(fastq_dir: Path) -> tuple[Path | None, Path | None, list[Path]]:
    gz_fastqs = sorted(fastq_dir.glob("*.fastq.gz")) + sorted(fastq_dir.glob("*.fq.gz"))
    pairs_1 = [p for p in gz_fastqs if p.name.endswith("_1.fastq.gz") or p.name.endswith("_1.fq.gz")]
    pairs_2 = [p for p in gz_fastqs if p.name.endswith("_2.fastq.gz") or p.name.endswith("_2.fq.gz")]
    if pairs_1 and pairs_2:
        return pairs_1[0], pairs_2[0], gz_fastqs
    return None, None, gz_fastqs


def validate_fastqs(paths: Iterable[Path], require_existing: bool = True) -> None:
    checked = list(paths)
    if not checked:
        raise PipelineError("No compressed FASTQ files were produced")
    for path in checked:
        if require_existing and (not path.exists() or path.stat().st_size == 0):
            raise PipelineError(f"FASTQ is missing or empty: {path}")


def fasta_stats(path: Path) -> tuple[int, int]:
    if not path.exists() or path.stat().st_size == 0:
        raise PipelineError(f"FASTA is missing or empty: {path}")
    opener = gzip.open if path.suffix == ".gz" else open
    contigs = 0
    bases = 0
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                contigs += 1
            else:
                bases += len(line.strip())
    return contigs, bases


def gz_has_reads(path: Path) -> bool:
    """True if the gzipped FASTQ contains at least one byte of data (an empty .gz is still ~20 bytes)."""
    with gzip.open(path, "rb") as handle:
        return bool(handle.read(1))


def parse_bowtie2_alignment_rate(log_path: Path) -> str:
    """Pull 'NN.NN' out of bowtie2's '... overall alignment rate' summary line."""
    if not log_path.exists():
        return ""
    match = re.search(r"([\d.]+)% overall alignment rate", log_path.read_text(errors="replace"))
    return match.group(1) if match else ""


def normalize_header(value: str) -> str:
    return " ".join(value.strip().lower().replace("_", " ").split())


def value_from(row: dict[str, str], *names: str) -> str:
    normalized = {normalize_header(key): value.strip() for key, value in row.items()}
    for name in names:
        value = normalized.get(normalize_header(name))
        if value is not None:
            return value
    return ""


def parse_checkm_qa(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        raise PipelineError(f"CheckM QA table not found: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise PipelineError(f"CheckM QA table is empty: {path}")
        rows: dict[str, dict[str, str]] = {}
        for row in reader:
            bin_id = value_from(row, "Bin Id", "Bin ID", "Bin")
            if bin_id:
                rows[bin_id] = row
        return rows


def remove_path(path: Path) -> None:
    if not path.exists():
        return
    if path.is_dir():
        shutil.rmtree(path)
    else:
        path.unlink()


class Pipeline:
    def __init__(self, config: PipelineConfig):
        self.config = config
        self.report_path = config.out / "report.tsv"
        self.host_index: Path | None = None

    def prepare_host_index(self) -> None:
        """Resolve --reference to a bowtie2 index prefix, building it once from a FASTA if needed."""
        ref = self.config.reference
        if ref is None:
            return
        if not ref.is_file():  # not a FASTA, so validate_environment confirmed it is an index prefix
            self.host_index = ref
            return
        prefix = self.config.out / "host_index" / ref.name
        built = bowtie2_index_file(prefix)
        if built is not None and built.stat().st_mtime >= ref.stat().st_mtime:
            self.host_index = prefix
            return
        logger = preflight_logger()
        runner = CommandRunner(dry_run=self.config.dry_run, logger=logger, env=build_env(self.config))
        prefix.parent.mkdir(parents=True, exist_ok=True)
        runner.run(["bowtie2-build", "--threads", str(self.config.threads), str(ref), str(prefix)])
        self.host_index = prefix

    def run(self) -> list[ReportRow]:
        validate_environment(self.config)
        self.config.out.mkdir(parents=True, exist_ok=True)
        self.config.scratch.mkdir(parents=True, exist_ok=True)
        self.prepare_host_index()
        accessions = parse_srr_list(self.config.srr_list)
        if not accessions:
            raise PipelineError("SRR list contains no accessions")
        existing_rows = load_report_rows(self.report_path)
        completed = {row.srr for row in existing_rows if row.status == "completed"}
        prior_by_srr = {srr: [row for row in existing_rows if row.srr == srr] for srr in accessions}
        report_rows = [row for row in existing_rows if row.srr not in accessions]
        for srr in accessions:
            if srr in completed and not self.config.force:
                report_rows.extend(prior_by_srr[srr])
                continue
            try:
                report_rows.extend(self.run_one(srr))
            except Exception as exc:
                report_rows.append(ReportRow(srr=srr, status="failed", failure_reason=str(exc)))
                if self.config.stop_on_error:
                    write_report(self.config.out, report_rows)
                    raise
            write_report(self.config.out, report_rows)
        return report_rows

    def run_one(self, srr: str) -> list[ReportRow]:
        ensure_free_space(self.config.scratch, self.config.min_free_gb)
        bins_out = self.config.out / "metabat2_bins" / srr
        run_scratch = self.config.scratch / srr
        bins_out.mkdir(parents=True, exist_ok=True)
        run_scratch.mkdir(parents=True, exist_ok=True)
        logger = setup_logger(run_scratch / "pipeline.log")
        env = build_env(self.config)
        runner = CommandRunner(dry_run=self.config.dry_run, logger=logger, env=env)
        try:
            fastqs = self.download_fastqs(srr, run_scratch, runner)
            if self.config.dry_run:
                all_fastqs = fastqs
                r1, r2 = (fastqs[0], fastqs[1]) if len(fastqs) >= 2 else (None, None)
            else:
                r1, r2, all_fastqs = detect_fastqs(run_scratch / "fastq")
            validate_fastqs(all_fastqs, require_existing=not self.config.dry_run)
            host_pct = ""
            if self.host_index is not None:
                r1, r2, all_fastqs, host_pct = self.remove_host_reads(srr, run_scratch, runner, r1, r2, all_fastqs)
                validate_fastqs(all_fastqs, require_existing=not self.config.dry_run)
            contigs = self.assemble(run_scratch, runner, r1, r2, all_fastqs)
            if self.config.dry_run:
                contig_count, assembly_bp = 0, 0
            else:
                contig_count, assembly_bp = fasta_stats(contigs)
            depth = self.depth(run_scratch, runner, contigs, r1, r2, all_fastqs)
            remove_path(run_scratch / "fastq")
            remove_path(run_scratch / "fastq_nohost")
            bin_paths = self.bin_contigs(srr, run_scratch, runner, contigs, depth)
            rows = self.run_checkm_and_keep_bins(
                srr=srr,
                bins_out=bins_out,
                run_scratch=run_scratch,
                runner=runner,
                bin_paths=bin_paths,
                contig_count=contig_count,
                assembly_bp=assembly_bp,
            )
            remove_path(run_scratch / "spades")
            remove_path(run_scratch / "contig_index")
            remove_path(run_scratch / "depth.txt")
            for row in rows:
                row.host_aligned_pct = host_pct
            return rows
        except Exception:
            logger.exception("SRR failed")
            raise
        finally:
            if not self.config.debug_keep_scratch:
                remove_path(run_scratch)

    def download_fastqs(self, srr: str, run_scratch: Path, runner: CommandRunner) -> list[Path]:
        sra_dir = run_scratch / "sra"
        fastq_dir = run_scratch / "fastq"
        tmp_dir = run_scratch / "tmp"
        sra_dir.mkdir(parents=True, exist_ok=True)
        fastq_dir.mkdir(parents=True, exist_ok=True)
        tmp_dir.mkdir(parents=True, exist_ok=True)
        runner.run([
            "prefetch",
            srr,
            "--output-directory",
            str(sra_dir),
            "--max-size",
            self.config.max_prefetch_size,
        ])
        sra_file = next(sra_dir.rglob(f"{srr}.sra"), None)
        fasterq_input = sra_file if sra_file else Path(srr)
        runner.run([
            "fasterq-dump",
            str(fasterq_input),
            "--split-files",
            "--threads",
            str(self.config.threads),
            "--temp",
            str(tmp_dir),
            "--outdir",
            str(fastq_dir),
        ])
        fastqs = sorted(fastq_dir.glob("*.fastq")) + sorted(fastq_dir.glob("*.fq"))
        if self.config.dry_run and not fastqs:
            fastqs = [fastq_dir / f"{srr}_1.fastq", fastq_dir / f"{srr}_2.fastq"]
        for path in fastqs:
            runner.run(["pigz", "-p", str(self.config.threads), str(path)])
        remove_path(sra_dir)
        remove_path(tmp_dir)
        return [Path(str(path) + ".gz") for path in fastqs]

    def remove_host_reads(
        self,
        srr: str,
        run_scratch: Path,
        runner: CommandRunner,
        r1: Path | None,
        r2: Path | None,
        all_fastqs: list[Path],
    ) -> tuple[Path | None, Path | None, list[Path], str]:
        """Align reads to the reference and keep only reads that did NOT align.

        Paired-end: a pair is kept only if BOTH mates are unmapped (samtools flag 12), so a pair is
        dropped when either mate hits the reference. bowtie2 emits mates adjacently, which is what
        `samtools fastq` needs, so no name-sort is required.
        Returns (r1, r2, all_fastqs, host alignment rate in percent) for the filtered reads.
        """
        assert self.host_index is not None
        out_dir = run_scratch / "fastq_nohost"
        out_dir.mkdir(parents=True, exist_ok=True)
        log_path = run_scratch / "host_bowtie2.log"
        threads = str(self.config.threads)
        bowtie_cmd = ["bowtie2", "-x", str(self.host_index), "-p", threads, "--very-sensitive"]
        if r1 and r2:
            out1 = out_dir / f"{srr}_1.fastq.gz"
            out2 = out_dir / f"{srr}_2.fastq.gz"
            bowtie_cmd.extend(["-1", str(r1), "-2", str(r2)])
            view_cmd = ["samtools", "view", "-u", "-f", "12", "-@", threads, "-"]
            fastq_cmd = [
                "samtools", "fastq", "-@", threads,
                "-1", str(out1), "-2", str(out2),
                "-0", "/dev/null", "-s", "/dev/null", "-",
            ]
            new_r1, new_r2, new_all = out1, out2, [out1, out2]
        elif all_fastqs:
            out_se = out_dir / f"{srr}.fastq.gz"
            bowtie_cmd.extend(["-U", str(all_fastqs[0])])
            view_cmd = ["samtools", "view", "-u", "-f", "4", "-@", threads, "-"]
            fastq_cmd = ["samtools", "fastq", "-@", threads, "-0", str(out_se), "-s", "/dev/null", "-"]
            new_r1, new_r2, new_all = None, None, [out_se]
        else:
            raise PipelineError("Cannot remove host reads without FASTQ inputs")
        runner.run_pipeline([bowtie_cmd, view_cmd, fastq_cmd], first_stderr=log_path)
        if self.config.dry_run:
            return new_r1, new_r2, new_all, ""
        runner.logger.info("host-removal bowtie2 summary:\n%s", log_path.read_text(errors="replace").strip())
        pct = parse_bowtie2_alignment_rate(log_path)
        validate_fastqs(new_all)
        if not all(gz_has_reads(path) for path in new_all):
            raise PipelineError(f"All reads aligned to the reference ({pct or '?'}%); nothing left to assemble")
        remove_path(run_scratch / "fastq")  # raw reads no longer needed; frees disk before assembly
        return new_r1, new_r2, new_all, pct

    def assemble(
        self,
        run_scratch: Path,
        runner: CommandRunner,
        r1: Path | None,
        r2: Path | None,
        all_fastqs: list[Path],
    ) -> Path:
        spades_dir = run_scratch / "spades"
        cmd = ["metaspades.py", "-t", str(self.config.threads), "-o", str(spades_dir)]
        if r1 and r2:
            cmd.extend(["-1", str(r1), "-2", str(r2)])
        elif all_fastqs:
            cmd.extend(["-s", str(all_fastqs[0])])
        else:
            raise PipelineError("Cannot assemble without FASTQ inputs")
        runner.run(cmd)
        contigs = spades_dir / "contigs.fasta"
        if self.config.dry_run:
            return contigs
        if not contigs.exists() or contigs.stat().st_size == 0:
            raise PipelineError(f"metaSPAdes did not produce contigs: {contigs}")
        return contigs

    def depth(
        self,
        run_scratch: Path,
        runner: CommandRunner,
        contigs: Path,
        r1: Path | None,
        r2: Path | None,
        all_fastqs: list[Path],
    ) -> Path:
        index_dir = run_scratch / "contig_index"
        index_dir.mkdir(parents=True, exist_ok=True)
        prefix = index_dir / "contigs"
        bam = run_scratch / "reads.sorted.bam"
        depth = run_scratch / "depth.txt"
        runner.run(["bowtie2-build", str(contigs), str(prefix)])
        bowtie_cmd = ["bowtie2", "-x", str(prefix), "-p", str(self.config.threads)]
        if r1 and r2:
            bowtie_cmd.extend(["-1", str(r1), "-2", str(r2)])
        elif all_fastqs:
            bowtie_cmd.extend(["-U", str(all_fastqs[0])])
        else:
            raise PipelineError("Cannot calculate depth without FASTQ inputs")
        sort_cmd = ["samtools", "sort", "-@", str(self.config.threads), "-o", str(bam), "-"]
        runner.run_bowtie_sort(bowtie_cmd, sort_cmd)
        runner.run(["samtools", "index", str(bam)])
        runner.run(["jgi_summarize_bam_contig_depths", "--outputDepth", str(depth), str(bam)])
        remove_path(bam)
        remove_path(Path(str(bam) + ".bai"))
        return depth

    def bin_contigs(self, srr: str, run_scratch: Path, runner: CommandRunner, contigs: Path, depth: Path) -> list[Path]:
        bins_dir = run_scratch / "bins"
        bins_dir.mkdir(parents=True, exist_ok=True)
        prefix = bins_dir / srr
        runner.run(["metabat2", "-i", str(contigs), "-a", str(depth), "-o", str(prefix)])
        if self.config.dry_run:
            return [bins_dir / f"{srr}.1.fa"]
        return sorted(bins_dir.glob(f"{srr}*.fa")) + sorted(bins_dir.glob(f"{srr}*.fasta"))

    def run_checkm_and_keep_bins(
        self,
        srr: str,
        bins_out: Path,
        run_scratch: Path,
        runner: CommandRunner,
        bin_paths: list[Path],
        contig_count: int,
        assembly_bp: int,
    ) -> list[ReportRow]:
        if not bin_paths:
            return [
                ReportRow(
                    srr=srr,
                    status="completed",
                    contig_count=contig_count,
                    assembly_bp=assembly_bp,
                    bin_count=0,
                    failure_reason="MetaBAT2 produced no bins",
                )
            ]
        for bin_path in bin_paths:
            if not self.config.dry_run:
                shutil.copy2(bin_path, bins_out / bin_path.name)
        checkm_dir = run_scratch / "checkm"
        qa_table = checkm_dir / "qa.tsv"
        runner.run([
            "checkm",
            "lineage_wf",
            "-t",
            str(self.config.threads),
            "-x",
            "fa",
            str(run_scratch / "bins"),
            str(checkm_dir),
        ])
        runner.run([
            "checkm",
            "qa",
            str(checkm_dir / "lineage.ms"),
            str(checkm_dir),
            "-o",
            "2",
            "--tab_table",
            "-f",
            str(qa_table),
        ])
        if self.config.dry_run:
            return [
                ReportRow(
                    srr=srr,
                    status="completed",
                    bin_name=bin_path.name,
                    marker_lineage="dry-run",
                    metabat2_bin_path=str(bins_out / bin_path.name),
                    contig_count=contig_count,
                    assembly_bp=assembly_bp,
                    bin_count=len(bin_paths),
                )
                for bin_path in bin_paths
            ]
        checkm_rows = parse_checkm_qa(qa_table)
        rows: list[ReportRow] = []
        for bin_path in bin_paths:
            destination = bins_out / bin_path.name
            qa = checkm_rows.get(bin_path.stem, {})
            rows.append(
                ReportRow(
                    srr=srr,
                    status="completed",
                    bin_name=bin_path.name,
                    marker_lineage=value_from(qa, "Marker lineage"),
                    lineage_uid=value_from(qa, "UID"),
                    genomes=value_from(qa, "# genomes"),
                    markers=value_from(qa, "# markers"),
                    marker_sets=value_from(qa, "# marker sets"),
                    completeness=value_from(qa, "Completeness"),
                    contamination=value_from(qa, "Contamination"),
                    strain_heterogeneity=value_from(qa, "Strain heterogeneity"),
                    genome_size_bp=value_from(qa, "Genome size"),
                    gc_percent=value_from(qa, "GC", "GC%"),
                    n50=value_from(qa, "N50 (contigs)", "N50"),
                    coding_density=value_from(qa, "Coding density"),
                    predicted_genes=value_from(qa, "# predicted genes", "Predicted genes"),
                    metabat2_bin_path=str(destination),
                    contig_count=contig_count,
                    assembly_bp=assembly_bp,
                    bin_count=len(bin_paths),
                )
            )
        return rows


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Low-disk NCBI SRR metagenome pipeline")
    parser.add_argument("--srr-list", required=True, type=Path, help="Text file with one SRR accession per line")
    parser.add_argument("--out", required=True, type=Path, help="Output directory")
    parser.add_argument("--scratch", required=True, type=Path, help="Scratch directory for bulky intermediates")
    parser.add_argument("--checkm-data", type=Path, help="Optional CheckM data directory; sets CHECKM_DATA_PATH")
    parser.add_argument(
        "--reference",
        type=Path,
        help="OPTIONAL. Reference genome to remove before assembly: a FASTA (index built once under OUT/host_index) "
        "or an existing bowtie2 index prefix. Reads that align are discarded; the rest are assembled. "
        "If omitted, all reads are assembled and no removal step runs.",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--min-free-gb", type=float, default=10.0)
    parser.add_argument("--max-prefetch-size", default="100G")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--stop-on-error", action="store_true")
    parser.add_argument("--debug-keep-scratch", action="store_true")
    parser.add_argument("--dry-run", action="store_true", help="Log commands without executing bioinformatics tools")
    preflight = parser.add_mutually_exclusive_group()
    preflight.add_argument(
        "--skip-preflight",
        action="store_true",
        help="Only check that tools exist on PATH; skip tool probes, CheckM data, writability and network checks",
    )
    preflight.add_argument(
        "--preflight-only",
        action="store_true",
        help="Run all environment checks (even with --dry-run) and exit without processing any accessions",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    config = PipelineConfig(
        srr_list=args.srr_list,
        out=args.out,
        scratch=args.scratch,
        checkm_data=args.checkm_data,
        reference=args.reference,
        threads=args.threads,
        min_free_gb=args.min_free_gb,
        max_prefetch_size=args.max_prefetch_size,
        force=args.force,
        stop_on_error=args.stop_on_error,
        debug_keep_scratch=args.debug_keep_scratch,
        dry_run=args.dry_run,
        skip_preflight=args.skip_preflight,
        preflight_only=args.preflight_only,
    )
    try:
        if config.preflight_only:
            validate_environment(config)
        else:
            Pipeline(config).run()
    except PipelineError as exc:
        print(f"ghostrunner: {exc}", file=sys.stderr)
        return 2
    except Exception as exc:
        print(f"ghostrunner: run failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
