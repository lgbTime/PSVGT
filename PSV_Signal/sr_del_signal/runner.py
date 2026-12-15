"""Public API for running DEL calling on a short-read BAM."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Optional

import pysam

from .build import ensure_scanner
from .model import DeletionResult, DeletionSignal


def _sample_name(bam_path: str, requested: Optional[str]) -> str:
    if requested:
        return requested
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for rg in bam.header.to_dict().get("RG", []):
            if rg.get("SM"):
                return rg["SM"]
    return "SAMPLE"


def call_deletions(
    bam: str,
    output_prefix: Optional[str] = None,
    *,
    region: Optional[str] = None,
    sample: Optional[str] = None,
    recall_mode: bool = False,
    min_mapq: Optional[int] = None,
    keep_artifacts: bool = True,
    scanner: Optional[str] = None,
) -> DeletionResult:
    """Call deletions from a coordinate-sorted BAM and return structured signals.

    Parameters
    ----------
    bam:
        Coordinate-sorted BAM. An index is required when ``region`` is used.
    output_prefix:
        Prefix for ``.vcf.gz``, evidence, depth, and summary files. If omitted,
        a temporary directory is used.
    region:
        Optional samtools region, e.g. ``"22"`` or ``"22:1000000-2000000"``.
    sample:
        VCF sample name. Defaults to the first BAM read-group ``SM``.
    recall_mode:
        Retain very low-MAPQ SA candidates when depth evidence is strong.
    min_mapq:
        Candidate mean-MAPQ cutoff. Overrides the mode default when supplied.
    keep_artifacts:
        Keep evidence/depth files. If false and ``output_prefix`` is omitted,
        the temporary directory is removed after signals are loaded.
    scanner:
        Optional path to a prebuilt ``scan_del`` executable.
    """
    bam = str(Path(bam).expanduser().resolve())
    if not Path(bam).is_file():
        raise FileNotFoundError(bam)
    if region and not Path(bam + ".bai").is_file() and not Path(bam.with_suffix(".bai")).is_file():
        raise FileNotFoundError(f"BAM index required for region {region!r}: {bam}.bai")

    temporary = tempfile.TemporaryDirectory(prefix="sr_del_signal_") if output_prefix is None else None
    base = Path(output_prefix).expanduser().resolve() if output_prefix else Path(temporary.name)
    base.parent.mkdir(parents=True, exist_ok=True)
    evidence = str(base) + ".evidence.tsv.gz"
    depth = str(base) + ".depth.tsv.gz"
    vcf = str(base) + ".vcf.gz"
    summary_path = vcf + ".json"

    scanner_path = Path(scanner).expanduser().resolve() if scanner else ensure_scanner()
    command = [str(scanner_path), "--bam", bam, "--evidence", evidence, "--depth", depth]
    if region:
        command += ["--region", region]
    subprocess.run(command, check=True)

    caller = Path(__file__).with_name("caller.py")
    command = [
        sys.executable, "-I", str(caller), "--bam", bam,
        "--evidence", evidence, "--depth", depth, "--output", vcf,
        "--sample", _sample_name(bam, sample),
    ]
    if recall_mode:
        command.append("--recall-mode")
    if min_mapq is not None:
        command += ["--min-mapq", str(min_mapq)]
    subprocess.run(command, check=True)

    signals = []
    with pysam.VariantFile(vcf) as handle:
        for record in handle:
            info = record.info
            gt = tuple(record.samples[0]["GT"])
            signals.append(DeletionSignal(
                chrom=record.contig,
                start=record.pos,
                end=record.stop,
                gt=(int(gt[0]), int(gt[1])),
                support=int(info["SUPPORT"]),
                split=int(info["SPLIT"]),
                cigar=int(info["CIGAR"]),
                pair=int(info["PAIR"]),
                mapq=float(info.get("MEANMAPQ", 0.0)),
                flank_depth=float(info["FLANKDEPTH"]),
                center_depth=float(info["CENTERDEPTH"]),
                allele_fraction=float(info["AF_EST"]),
                filter="PASS" if "PASS" in record.filter else ";".join(record.filter.keys()),
                qual=float(record.qual),
            ))
    summary = json.loads(Path(summary_path).read_text()) if Path(summary_path).is_file() else {}

    if temporary is not None and not keep_artifacts:
        temporary.cleanup()
    return DeletionResult(signals, vcf, evidence, depth, summary)
