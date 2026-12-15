#!/usr/bin/env python3
"""Cluster DEL evidence, genotype candidates with read depth, and write VCF.

Inputs are produced by scan_del. Coordinates are 0-based half-open internally;
VCF output uses POS=left-1 and END=right, matching the supplied truth convention.
Requires pysam, NumPy, and SciPy for reading/writing VCF, depth tracks, and
candidate discovery.
"""
import argparse
import bisect
import gzip
import json
import math
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam
from scipy.ndimage import median_filter


@dataclass
class Candidate:
    chrom: str
    left: int
    right: int
    split: int = 0
    cigar: int = 0
    pair: int = 0
    mapq: float = 0.0

    @property
    def size(self):
        return self.right - self.left

    @property
    def spanning(self):
        return self.split + self.cigar


def candidates_from_evidence(path):
    """Read clustered deletion evidence rows."""
    candidates = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8 or fields[0] != "CLUSTER":
                continue
            candidates.append(Candidate(fields[1], int(fields[2]), int(fields[3]),
                                        int(fields[4]), int(fields[5]), int(fields[6]),
                                        float(fields[7])))
    return merge_candidates(candidates)


def read_clip_clusters(path):
    """Read paired soft-clip breakpoint clusters emitted by scan_del."""
    clips = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.startswith("CLIPCLUSTER\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            chrom, side, pos, count, mapq = f[1], f[2], int(f[3]), int(f[4]), float(f[5])
            clips.setdefault(chrom, {"R": [], "L": []})[side].append((pos, count, mapq))
    for sides in clips.values():
        for side in sides:
            sides[side].sort()
    return clips


def discover_depth_candidates(depth, clips, max_size=2000000):
    """Find depth-drop intervals supported by clipped reads at both breakpoints.

    The 100-bp depth track nominates intervals; soft-clip clusters supply precise
    breakpoints. Requiring both signals keeps ordinary coverage noise from
    becoming calls. Long deletions are left to split/pair evidence.
    """
    discovered = []
    for chrom, values in depth.values.items():
        if chrom not in clips or values.size < 101:
            continue
        baseline = median_filter(values, size=101, mode="nearest")
        low = ((values < 0.75 * baseline) & (baseline >= 1000))
        indices = np.flatnonzero(low)
        if not indices.size:
            continue
        groups = np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)
        right_sites = clips[chrom]["R"]
        left_sites = clips[chrom]["L"]
        right_pos = [x[0] for x in right_sites]
        left_pos = [x[0] for x in left_sites]
        for group in groups:
            if not len(group) or len(group) > 100:
                continue
            approx_left = int(group[0]) * depth.bin_size
            approx_right = int(group[-1] + 1) * depth.bin_size
            r0 = bisect.bisect_left(right_pos, approx_left)
            r1 = bisect.bisect_right(right_pos, approx_right + 150)
            l0 = bisect.bisect_left(left_pos, approx_left - 150)
            l1 = bisect.bisect_right(left_pos, approx_left + 150)
            right_choices = [x for x in right_sites[r0:r1] if x[1] >= 2]
            left_choices = [x for x in left_sites[l0:l1] if x[1] >= 2]
            if not right_choices or not left_choices:
                continue
            pairs = [(min(rc[1], lc[1]), rc[1] + lc[1], rc, lc)
                     for rc in right_choices for lc in left_choices
                     if 30 <= rc[0] - lc[0] <= max_size]
            if not pairs:
                continue
            _, _, rc, lc = max(pairs, key=lambda x: (x[0], x[1]))
            discovered.append(Candidate(chrom, lc[0], rc[0], split=min(rc[1], lc[1]),
                                        mapq=(rc[2] + lc[2]) / 2))
    return discovered


def merge_candidates(candidates):
    candidates = sorted(candidates, key=lambda c: (c.chrom, c.left, c.right))
    merged = []
    for c in candidates:
        if merged:
            a = merged[-1]
            right_tol = max(100, int(a.size * 0.20))
            same_chrom = a.chrom == c.chrom
            close_left = abs(a.left - c.left) <= 150
            close_right = abs(a.right - c.right) <= right_tol
            similar_size = 0.80 <= c.size / a.size <= 1.20
            if same_chrom and close_left and close_right and similar_size:
                # Prefer the partition with more precise split/CIGAR evidence.
                if c.spanning > a.spanning:
                    a.left, a.right = c.left, c.right
                total = a.spanning + c.spanning + a.pair + c.pair
                a.mapq = (a.mapq * (a.spanning + a.pair)
                          + c.mapq * (c.spanning + c.pair)) / max(total, 1)
                a.split += c.split
                a.cigar += c.cigar
                a.pair += c.pair
                continue
        merged.append(c)
    return merged


class Depth:
    """Dense 100-bp aligned-base counts loaded in one streaming pass."""

    def __init__(self, path, contig_lengths, bin_size=100):
        self.bin_size = bin_size
        self.values = {chrom: np.zeros((length + bin_size - 1) // bin_size,
                                       dtype=np.float64)
                       for chrom, length in contig_lengths.items()}
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) != 4 or f[0] not in self.values:
                    continue
                start = int(f[1]) // bin_size
                if start < len(self.values[f[0]]):
                    self.values[f[0]][start] = float(f[3])

    def depth(self, chrom, start, end):
        values = self.values.get(chrom)
        if values is None:
            return 0.0
        first = start // self.bin_size
        last = (end - 1) // self.bin_size
        if first == last:
            if first >= len(values):
                return 0.0
            overlap = min(end, (first + 1) * self.bin_size) - max(start, first * self.bin_size)
            return float(values[first] * overlap / self.bin_size)
        selected = values[first:last + 1]
        selected = selected[selected > 0]
        return float(np.median(selected) / self.bin_size) if selected.size else 0.0

    def flank_depth(self, c, contig_lengths, window=5000):
        left = self.depth(c.chrom, max(0, c.left - window), max(0, c.left - 100))
        right = self.depth(c.chrom, c.right + 100,
                           min(contig_lengths.get(c.chrom, c.right + window), c.right + window))
        vals = [x for x in (left, right) if x > 0]
        return statistics.median(vals) if vals else 0.0

    def center_depth(self, c):
        mid = (c.left + c.right) // 2
        return self.depth(c.chrom, max(0, mid - 100), mid + 100)


class BamDepth:
    """Targeted base-level depth for precise short-deletion genotyping."""

    def __init__(self, bam):
        self.bam = bam

    @staticmethod
    def usable(read):
        return (read.mapping_quality >= 20
                and not (read.is_unmapped or read.is_secondary or read.is_supplementary
                         or read.is_duplicate or read.is_qcfail))

    def region_profile(self, chrom, start, end):
        if end <= start:
            return np.zeros(0, dtype=np.float64)
        start = max(0, start)
        arrays = self.bam.count_coverage(chrom, start, end, quality_threshold=20,
                                         read_callback=self.usable)
        if not arrays:
            return np.zeros(0, dtype=np.float64)
        return np.asarray(arrays, dtype=np.float64).sum(axis=0)

    def region_depth(self, chrom, start, end):
        per_base = self.region_profile(chrom, start, end)
        return float(per_base.mean()) if per_base.size else 0.0

    def flank_depth(self, c, contig_lengths, window=500):
        left = self.region_depth(c.chrom, c.left - window, c.left)
        right = self.region_depth(c.chrom, c.right,
                                  min(contig_lengths[c.chrom], c.right + window))
        vals = [x for x in (left, right) if x > 0]
        return statistics.median(vals) if vals else 0.0

    def center_depth(self, c):
        if c.size <= 500:
            return self.region_depth(c.chrom, c.left, c.right)
        mid = (c.left + c.right) // 2
        return self.region_depth(c.chrom, mid - 250, mid + 250)


def genotype(c, depth, contig_lengths, read_length, hom_threshold):
    """Return GT, GQ, flank depth, center depth, normalized depth, support AF.

    Long deletions use deletion-center depth versus local flanks. For deletions
    too short for a stable depth estimate, the fraction of spanning reads among
    local coverage estimates the deletion allele fraction.
    """
    flank = depth.flank_depth(c, contig_lengths)
    use_rd = flank >= 5 and ((isinstance(depth, BamDepth) and c.size <= 1000)
                             or (not isinstance(depth, BamDepth) and c.size >= 300))
    center = depth.center_depth(c) if use_rd else flank
    ratio = center / flank if flank > 0 else 0.0
    if use_rd:
        af = max(0.0, 1.0 - ratio)
        if ratio <= 1.0 - hom_threshold:
            gt, gq = "1/1", min(99, int(10 + af * 60))
        elif ratio <= 0.75:
            gt, gq = "0/1", min(99, int(5 + (1 - abs(ratio - 0.5)) * 50))
        else:
            gt, gq = "0/0", 0
    else:
        expected_span_depth = c.spanning * read_length / max(read_length + c.size, 1)
        af = min(1.0, expected_span_depth / flank) if flank > 0 else (1.0 if c.spanning else 0.0)
        if af >= hom_threshold:
            gt, gq = "1/1", min(99, int(af * 60))
        else:
            gt, gq = "0/1", min(60, 10 + c.spanning * 5 + c.pair * 3)
    return gt, gq, flank, center, ratio, af


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", required=True, help="scan_del evidence TSV[.gz]")
    parser.add_argument("--depth", required=True, help="scan_del 100-bp depth TSV[.gz]")
    parser.add_argument("--bam", required=True, help="BAM used for contig lengths")
    parser.add_argument("--output", required=True, help="Output VCF[.gz]")
    parser.add_argument("--sample", help="Sample name (default: first BAM read group SM)")
    parser.add_argument("--min-size", type=int, default=30)
    parser.add_argument("--max-size", type=int, default=2000000)
    parser.add_argument("--min-mapq", type=float, default=10)
    parser.add_argument("--recall-mode", action="store_true",
                        help="Retain very low-MAPQ SA candidates when supported by depth")
    parser.add_argument("--read-length", type=int, default=150)
    parser.add_argument("--hom-threshold", type=float, default=0.75)
    parser.add_argument("--bin-size", type=int, default=100)
    parser.add_argument("--keep-low-support", action="store_true")
    parser.add_argument("--disable-depth-discovery", action="store_true",
                        help="Disable soft-clip + depth candidate discovery")
    args = parser.parse_args()
    if args.recall_mode:
        args.min_mapq = 0

    with pysam.AlignmentFile(args.bam, "rb") as bam:
        contig_lengths = dict(zip(bam.references, bam.lengths))
        sample = args.sample
        if not sample:
            for rg in bam.header.to_dict().get("RG", []):
                if rg.get("SM"):
                    sample = rg["SM"]
                    break
        sample = sample or "SAMPLE"

    candidates = candidates_from_evidence(args.evidence)
    depth = Depth(args.depth, contig_lengths, args.bin_size)
    if not args.disable_depth_discovery:
        clips = read_clip_clusters(args.evidence)
        depth_candidates = discover_depth_candidates(depth, clips, args.max_size)
        candidates = merge_candidates(candidates + depth_candidates)
        print(f"Discovered {len(depth_candidates)} depth+clip candidates", file=sys.stderr)
    candidates = [c for c in candidates if args.min_size <= c.size <= args.max_size
                  and c.mapq >= args.min_mapq]
    calls = []
    counts = {"candidates": len(candidates), "pass": 0, "low_support": 0, "ref_gt": 0}
    with pysam.AlignmentFile(args.bam, "rb") as bam:
        precise_depth = BamDepth(bam)
        for c in candidates:
            if c.spanning == 0 and c.pair >= 4 and c.size >= 10000:
                counts["pair_only_long_filtered"] = counts.get("pair_only_long_filtered", 0) + 1
                continue
            support_ok = c.spanning >= 2 or (c.spanning >= 1 and c.pair >= 3) or c.pair >= 4
            genotype_depth = precise_depth if c.size <= 1000 else depth
            gt, gq, flank, center, ratio, af = genotype(c, genotype_depth, contig_lengths,
                                                        args.read_length, args.hom_threshold)
            if gt == "0/0":
                counts["ref_gt"] += 1
                continue
            rescued = (not support_ok and c.spanning >= 1 and c.size <= 1000
                       and flank >= 10 and ratio <= 0.65)
            weak_sa = c.mapq < 20
            weak_depth_ok = (flank >= 10 and ratio <= 0.65
                             and (support_ok or (c.spanning >= 1 and ratio <= 0.50)))
            weak_sa_allowed = c.size <= 10000 and c.spanning >= 3 and weak_depth_ok
            if weak_sa and not weak_sa_allowed:
                counts["weak_sa_filtered"] = counts.get("weak_sa_filtered", 0) + 1
                continue
            if not support_ok and not rescued and not args.keep_low_support:
                counts["low_support"] += 1
                continue
            if rescued:
                counts["rescued_by_depth"] = counts.get("rescued_by_depth", 0) + 1
            counts["pass"] += 1
            calls.append((c, gt, gq, flank, center, ratio, af))

    # Write VCF directly; keeping records in a list is cheap (usually <100k).
    lines = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowSupport,Description="Insufficient independent deletion evidence">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the deletion">',
        '##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description="Total supporting evidence">',
        '##INFO=<ID=SPLIT,Number=1,Type=Integer,Description="Split-read evidence">',
        '##INFO=<ID=CIGAR,Number=1,Type=Integer,Description="CIGAR deletion evidence">',
        '##INFO=<ID=PAIR,Number=1,Type=Integer,Description="Outward-facing pair evidence">',
        '##INFO=<ID=FLANKDEPTH,Number=1,Type=Float,Description="Median local flank depth">',
        '##INFO=<ID=MEANMAPQ,Number=1,Type=Float,Description="Mean evidence mapping quality">',
        '##INFO=<ID=CENTERDEPTH,Number=1,Type=Float,Description="Median deletion-center depth">',
        '##INFO=<ID=AF_EST,Number=1,Type=Float,Description="Estimated deletion allele fraction">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##source=DELShort v0.1',
    ]
    lines += [f"##contig=<ID={chrom},length={length}>" for chrom, length in contig_lengths.items()]
    header = pysam.VariantHeader()
    for line in lines:
        header.add_line(line)
    header.add_sample(sample)
    mode = "wz" if args.output.endswith(".gz") else "w"
    out = pysam.VariantFile(args.output, mode, header=header)
    for c, gt, gq, flank, center, ratio, af in calls:
        record = out.new_record()
        record.contig = c.chrom
        record.pos = max(1, c.left)
        record.id = f"DELShort_{c.chrom}_{c.left}_{c.right}"
        record.ref = "N"
        record.alts = ("<DEL>",)
        support = c.spanning + c.pair
        support_ok = c.spanning >= 2 or (c.spanning >= 1 and c.pair >= 3) or c.pair >= 4
        rescued = (not support_ok and c.spanning >= 1 and c.size <= 1000
                   and flank >= 10 and ratio <= 0.65)
        weak_depth_ok = (flank >= 10 and ratio <= 0.65
                         and (support_ok or (c.spanning >= 1 and ratio <= 0.50)))
        weak_sa_allowed = c.size <= 10000 and c.spanning >= 3 and weak_depth_ok
        record.filter.add("PASS" if (support_ok or rescued) and (c.mapq >= 20 or weak_sa_allowed)
                          else "LowSupport")
        record.qual = min(999, int(10 * math.log2(1 + support) + 20 * min(1.0, c.mapq / 60)))
        record.info["SVTYPE"] = "DEL"
        record.stop = c.right
        record.info["SVLEN"] = -c.size
        record.info["SUPPORT"] = support
        record.info["MEANMAPQ"] = round(c.mapq, 3)
        record.info["SPLIT"] = c.split
        record.info["CIGAR"] = c.cigar
        record.info["PAIR"] = c.pair
        record.info["FLANKDEPTH"] = round(flank, 3)
        record.info["CENTERDEPTH"] = round(center, 3)
        record.info["AF_EST"] = round(af, 4)
        record.samples[0]["GT"] = tuple(int(x) for x in gt.split("/"))
        record.samples[0]["GQ"] = gq
        out.write(record)
    out.close()
    counts["heterozygous"] = sum(x[1] == "0/1" for x in calls)
    counts["homozygous"] = sum(x[1] == "1/1" for x in calls)
    summary = {"counts": counts, "arguments": vars(args)}
    print(json.dumps(summary, indent=2), file=sys.stderr)
    summary_path = args.output + ".json"
    Path(summary_path).write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
