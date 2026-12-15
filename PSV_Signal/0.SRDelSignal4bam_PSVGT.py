#!/usr/bin/env python3
"""Adapt DELShort BAM calls to PSVGT chromosome signal files.

Input is a coordinate-sorted short-read BAM. Output is the standard PSVGT
per-chromosome raw record and clustered DEL signal schema, so the existing
ACCSV/population clustering and SR genotyping stages can consume it directly.
"""
import argparse
import gzip
from pathlib import Path
import sys

import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from sr_del_signal import call_deletions  # noqa: E402


SIGNAL_HEADER = (
    "#Target_name\tTarget_start\tTarget_end\tSVlen\tSVID\tSVType\tseq\t"
    "cluster_size\tsv_rate\tmaq\treadsID\n"
)


def chromosome_sizes(fai):
    sizes = {}
    with open(fai) as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            sizes[fields[0]] = int(fields[1])
    return sizes


def depth_totals(path):
    totals = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 4:
                totals[fields[0]] = totals.get(fields[0], 0) + int(fields[3])
    return totals


def write_psvgt_signals(result, prefix, sizes, min_size, max_size):
    by_chrom = {chrom: [] for chrom in sizes}
    for signal in result.signals:
        if signal.chrom not in by_chrom or not (min_size <= signal.size <= max_size):
            continue
        by_chrom[signal.chrom].append(signal)

    totals = depth_totals(result.depth_path)
    for chrom, chrom_size in sizes.items():
        raw_path = f"{prefix}_{chrom}.record.txt"
        signal_path = f"{raw_path}_DEL.signal"
        with open(raw_path, "w") as raw, open(signal_path, "w") as clustered:
            clustered.write(SIGNAL_HEADER)
            for signal in sorted(by_chrom[chrom], key=lambda x: (x.start, x.end)):
                start = signal.start
                end = signal.end - 1  # PSVGT raw DEL records use inclusive end
                svid = f"{chrom}:{start}-{end}_DEL={signal.size}"
                maq = int(round(signal.mapq))
                raw.write(
                    f"{chrom}\t{svid}\t{start}\t{end}\t{signal.size}\t{maq}\t"
                    f"{svid}\tDEL\t*\n"
                )
                clustered.write(
                    f"{chrom}\t{start}\t{end}\t{signal.size}\t{svid}\tDEL\t*\t"
                    f"{signal.support}\t{signal.allele_fraction:.6f}\t{maq}\t{svid}\n"
                )
        # These files are part of the standard PSVGT chromosome output set.
        Path(raw_path + ".cov").write_text("")
        Path(raw_path + ".suppAlign").write_text("")
        Path(raw_path + ".breakpoint").write_text("")
        total = totals.get(chrom, 0)
        average = round(total / chrom_size, 2) if chrom_size else 0.0
        Path(raw_path + ".depth").write_text(
            f"{chrom}\t{chrom_size}\t{total}\t{average}\n"
        )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-b", "--bam", required=True)
    parser.add_argument("-o", "--outdir", required=True)
    parser.add_argument("-fai", "--fai", required=True)
    parser.add_argument("-m", "--min", dest="min_size", type=int, default=40)
    parser.add_argument("-M", "--max", dest="max_size", type=int, default=10000000)
    parser.add_argument("-maq", "--maq", type=int, default=20)
    parser.add_argument("--recall-mode", action="store_true")
    args = parser.parse_args(argv)

    bam = Path(args.bam).expanduser().resolve()
    if not bam.is_file():
        parser.error(f"BAM does not exist: {bam}")
    sizes = chromosome_sizes(args.fai)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    sample = bam.stem
    prefix = outdir / sample
    result = call_deletions(
        str(bam), str(prefix), sample=sample, recall_mode=args.recall_mode,
        min_mapq=0 if args.recall_mode else 10,
    )
    write_psvgt_signals(result, str(prefix), sizes, args.min_size, args.max_size)
    print(f"DEL signals: {len(result.signals)}; prefix: {prefix}")


if __name__ == "__main__":
    main()
