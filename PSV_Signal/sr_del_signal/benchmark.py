#!/usr/bin/env python3
"""Evaluate symbolic DEL calls against a truth VCF without pysam.

Coordinates follow the simulated truth/caller convention: POS is a 1-based
anchor, END is the right breakpoint, and SVLEN is negative with
END == POS + SVLEN.  Only INFO/SVTYPE=DEL records with a non-reference GT are
considered.  The first sample is used; FILTER values do not exclude records.

Matching is performed independently on each chromosome after normalizing
contig aliases (for example, ``chr1`` and ``1``).  A candidate edge must pass
both the absolute POS tolerance and the inclusive size-ratio interval
[1-size_ratio, 1+size_ratio], where size_ratio means call_size/truth_size.
Connected candidate components are matched one-to-one.  Matching maximizes
cardinality first and then minimizes total absolute POS error.  Small
components use a standard-library Hungarian dynamic program; sufficiently
dense large components use scipy's linear-sum assignment when available;
other components use a standard-library min-cost maximum-flow solver.

Genotype concordance compares canonical allele multisets: phasing and allele
order are ignored, while ploidy and missing alleles are retained.  Thus 0/1,
1/0, and 1|0 are equivalent, but 1 and 1/1 are not.

Size bins are <100, [100,300), [300,1000), [1000,10000], and >10000 bp.
TP/FN are stratified by truth size or truth genotype; FP is stratified by
unmatched call size or call genotype.  A cross-bin/genotype match is a TP in
its truth stratum and is not an FP in its call stratum.

Outputs are PREFIX.metrics.json, PREFIX.matched.tsv,
PREFIX.unmatched_truth.tsv, and PREFIX.unmatched_calls.tsv.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import heapq
import json
import math
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


SIZE_BINS = ("<100", "100-300", "300-1000", "1000-10000", ">10000")
DP_CELL_LIMIT = 40_000
SCIPY_CELL_LIMIT = 4_000_000
DENSE_MIN_CELLS = 4_096


@dataclass(frozen=True)
class VCFRecord:
    uid: int
    chrom: str
    original_chrom: str
    pos: int
    end: int
    size: int
    ident: str
    gt: str
    gt_alleles: Tuple[object, ...]
    line_number: int


@dataclass
class ParseStats:
    data_records: int = 0
    included: int = 0
    skipped_non_del: int = 0
    skipped_reference_or_missing_gt: int = 0
    skipped_malformed: int = 0

    def as_dict(self) -> dict:
        return {
            "data_records": self.data_records,
            "included_del_nonreference": self.included,
            "skipped_non_del": self.skipped_non_del,
            "skipped_reference_or_missing_gt": self.skipped_reference_or_missing_gt,
            "skipped_malformed": self.skipped_malformed,
        }


class FlowEdge:
    __slots__ = ("to", "rev", "cap", "cost")

    def __init__(self, to: int, rev: int, cap: int, cost: int) -> None:
        self.to = to
        self.rev = rev
        self.cap = cap
        self.cost = cost


def canonical_contig(chrom: str) -> str:
    """Normalize common chromosome aliases without altering numeric coordinates."""
    name = chrom.strip().upper()
    if name.startswith("CHR"):
        name = name[3:]
    if name == "MT":
        name = "M"
    return name


def parse_info(text: str) -> Dict[str, Optional[str]]:
    info: Dict[str, Optional[str]] = {}
    for item in text.split(";"):
        if not item or item == ".":
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = None
    return info


def parse_int(value: Optional[str]) -> Optional[int]:
    if value is None:
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def canonical_genotype(sample_field: str, format_field: str) -> Optional[Tuple[str, Tuple[object, ...]]]:
    """Return (display GT, canonical alleles), or None when GT is absent/missing."""
    formats = format_field.split(":")
    if "GT" not in formats:
        return None
    values = sample_field.split(":")
    gt_index = formats.index("GT")
    if gt_index >= len(values):
        return None
    raw_gt = values[gt_index]
    if not raw_gt or raw_gt == ".":
        return None

    tokens = raw_gt.replace("|", "/").split("/")
    if not tokens or any(token == "" for token in tokens):
        return None

    alleles: List[object] = []
    display: List[str] = []
    for token in tokens:
        if token == ".":
            allele: object = None
        elif token.isdigit():
            allele = int(token)
        else:
            # Preserve unusual called allele labels rather than silently losing them.
            allele = token
        alleles.append(allele)
        display.append(token)

    def allele_key(allele: object) -> Tuple[int, object]:
        if allele is None:
            return (0, 0)
        if isinstance(allele, int):
            return (1, allele)
        return (2, str(allele))

    canonical = tuple(sorted(alleles, key=allele_key))
    normalized = "/".join(sorted(display, key=lambda x: (-1 if x == "." else int(x) if x.isdigit() else 10**30)))
    return normalized, canonical


def is_nonreference(alleles: Sequence[object]) -> bool:
    return any(allele is not None and allele != 0 and allele != "0" for allele in alleles)


def open_vcf(path: str):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def read_vcf(path: str) -> Tuple[List[VCFRecord], ParseStats]:
    """Read DEL/non-reference records; input need not be sorted or have a header."""
    records: List[VCFRecord] = []
    stats = ParseStats()
    sample_column: Optional[int] = None

    with open_vcf(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##") or not line.strip():
                continue
            if line.startswith("#CHROM"):
                columns = line.rstrip("\r\n").split("\t")
                # VCF fixed columns end at FORMAT (index 8); the first sample is 9.
                sample_column = 9 if len(columns) >= 10 else None
                continue
            if line.startswith("#"):
                continue

            stats.data_records += 1
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                stats.skipped_malformed += 1
                continue

            info = parse_info(fields[7])
            if str(info.get("SVTYPE", "")).upper() != "DEL":
                stats.skipped_non_del += 1
                continue

            format_field = fields[8] if len(fields) >= 9 else ""
            if sample_column is None:
                # Headerless VCFs use the same fixed-column layout as headed VCFs.
                sample_field = fields[9] if len(fields) >= 10 else ""
            else:
                sample_field = fields[sample_column] if sample_column < len(fields) else ""
            parsed_gt = canonical_genotype(sample_field, format_field)
            if parsed_gt is None:
                stats.skipped_reference_or_missing_gt += 1
                continue
            gt, gt_alleles = parsed_gt
            if not is_nonreference(gt_alleles):
                stats.skipped_reference_or_missing_gt += 1
                continue

            pos = parse_int(fields[1])
            if pos is None or pos < 1:
                stats.skipped_malformed += 1
                continue
            svlen = parse_int(info.get("SVLEN"))
            end = parse_int(info.get("END"))
            if svlen is not None:
                size = abs(svlen)
            elif end is not None and end > pos:
                size = end - pos
            else:
                stats.skipped_malformed += 1
                continue
            if size <= 0:
                stats.skipped_malformed += 1
                continue
            # Keep a coherent right breakpoint even when one coordinate was absent.
            if end is None or end != pos + size:
                end = pos + size

            chrom = fields[0].strip()
            if not chrom:
                stats.skipped_malformed += 1
                continue
            records.append(
                VCFRecord(
                    uid=len(records),
                    chrom=canonical_contig(chrom),
                    original_chrom=chrom,
                    pos=pos,
                    end=end,
                    size=size,
                    ident=fields[2],
                    gt=gt,
                    gt_alleles=gt_alleles,
                    line_number=line_number,
                )
            )
            stats.included += 1

    return records, stats


def size_bin(size: int) -> str:
    if size < 100:
        return "<100"
    if size < 300:
        return "100-300"
    if size < 1000:
        return "300-1000"
    if size <= 10_000:
        return "1000-10000"
    return ">10000"


def record_sort_key(record: VCFRecord) -> tuple:
    return (record.chrom, record.pos, record.end, record.size, record.ident, record.uid)


class UnionFind:
    def __init__(self, size: int) -> None:
        self.parent = list(range(size))
        self.rank = [0] * size

    def find(self, item: int) -> int:
        parent = self.parent
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    def union(self, left: int, right: int) -> None:
        left = self.find(left)
        right = self.find(right)
        if left == right:
            return
        if self.rank[left] < self.rank[right]:
            left, right = right, left
        self.parent[right] = left
        if self.rank[left] == self.rank[right]:
            self.rank[left] += 1


def hungarian_min_cost(cost: Sequence[Sequence[int]]) -> List[int]:
    """Rectangular Hungarian assignment requiring n <= m; returns column per row."""
    n = len(cost)
    if n == 0:
        return []
    m = len(cost[0])
    if n > m:
        raise ValueError("Hungarian assignment requires rows <= columns")
    u = [0] * (n + 1)
    v = [0] * (m + 1)
    p = [0] * (m + 1)
    way = [0] * (m + 1)
    infinity = float("inf")

    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [infinity] * (m + 1)
        used = [False] * (m + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = infinity
            j1 = 0
            row = cost[i0 - 1]
            for j in range(1, m + 1):
                if not used[j]:
                    cur = row[j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            if not math.isfinite(delta):
                raise ValueError("Assignment matrix has no finite complete matching")
            for j in range(m + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break

    assignment = [-1] * n
    for j in range(1, m + 1):
        if p[j] != 0:
            assignment[p[j] - 1] = j - 1
    return assignment


def match_component_dp(n: int, m: int, edges: Sequence[Tuple[int, int, int]]) -> List[Tuple[int, int, int]]:
    """Maximum-cardinality, minimum-position-error assignment using Hungarian DP."""
    max_error = max((edge[2] for edge in edges), default=0)
    # A dummy assignment costs one reward.  Taking a real edge saves that reward
    # but adds position error, so cardinality dominates before error is minimized.
    reward = (n + 1) * (max_error + 1)
    forbidden = (n + 1) * (reward + max_error + 1)
    cost = [[forbidden] * m + [reward] * n for _ in range(n)]
    for truth_index, call_index, error in edges:
        cost[truth_index][call_index] = error
    assignment = hungarian_min_cost(cost)
    result = []
    for truth_index, call_index in enumerate(assignment):
        if call_index < m:
            error = cost[truth_index][call_index]
            if error != forbidden:
                result.append((truth_index, call_index, error))
    return result


def match_component_scipy(n: int, m: int, edges: Sequence[Tuple[int, int, int]]) -> Optional[List[Tuple[int, int, int]]]:
    """Use SciPy only for dense components; return None when it is unavailable."""
    try:
        import numpy as np
        from scipy.optimize import linear_sum_assignment
    except ImportError:
        return None

    max_error = max((edge[2] for edge in edges), default=0)
    reward = (n + 1) * (max_error + 1)
    forbidden = float((n + 1) * (reward + max_error + 1))
    # One private dummy column per truth allows unmatched truths.  Its reward-like
    # cost makes maximum cardinality dominate before position error is minimized.
    cost = np.full((n, m + n), forbidden, dtype=np.float64)
    cost[:, m:] = float(reward)
    for truth_index, call_index, error in edges:
        cost[truth_index, call_index] = float(error)
    rows, columns = linear_sum_assignment(cost)
    result = []
    for truth_index, call_index in zip(rows.tolist(), columns.tolist()):
        if call_index < m and cost[truth_index, call_index] != forbidden:
            result.append((truth_index, call_index, int(cost[truth_index, call_index])))
    return result


def match_component_flow(n: int, m: int, edges: Sequence[Tuple[int, int, int]]) -> List[Tuple[int, int, int]]:
    """Sparse min-cost maximum-flow matching with successive shortest paths."""
    source = 0
    truth_offset = 1
    call_offset = truth_offset + n
    sink = call_offset + m
    graph: List[List[FlowEdge]] = [[] for _ in range(sink + 1)]

    def add_edge(start: int, end: int, cost: int) -> FlowEdge:
        forward = FlowEdge(end, len(graph[end]), 1, cost)
        backward = FlowEdge(start, len(graph[start]), 0, -cost)
        graph[start].append(forward)
        graph[end].append(backward)
        return forward

    for truth_index in range(n):
        add_edge(source, truth_offset + truth_index, 0)
    tracked_edges = []
    for truth_index, call_index, error in edges:
        forward = add_edge(truth_offset + truth_index, call_offset + call_index, error)
        tracked_edges.append((truth_index, call_index, error, forward))
    for call_index in range(m):
        add_edge(call_offset + call_index, sink, 0)

    node_count = sink + 1
    potential = [0] * node_count
    infinity = float("inf")
    while True:
        distance = [infinity] * node_count
        previous: List[Optional[Tuple[int, int]]] = [None] * node_count
        distance[source] = 0
        queue = [(0, source)]
        while queue:
            dist, node = heapq.heappop(queue)
            if dist != distance[node]:
                continue
            for edge_index, edge in enumerate(graph[node]):
                if edge.cap <= 0:
                    continue
                candidate = dist + edge.cost + potential[node] - potential[edge.to]
                if candidate < distance[edge.to]:
                    distance[edge.to] = candidate
                    previous[edge.to] = (node, edge_index)
                    heapq.heappush(queue, (candidate, edge.to))
        if not math.isfinite(distance[sink]):
            break
        for node in range(node_count):
            if math.isfinite(distance[node]):
                potential[node] += distance[node]
        node = sink
        while node != source:
            prior = previous[node]
            if prior is None:
                raise RuntimeError("Incomplete augmenting path")
            prior_node, edge_index = prior
            edge = graph[prior_node][edge_index]
            edge.cap -= 1
            graph[node][edge.rev].cap += 1
            node = prior_node

    return [
        (truth_index, call_index, error)
        for truth_index, call_index, error, forward in tracked_edges
        if forward.cap == 0
    ]


def match_component(n: int, m: int, edges: Sequence[Tuple[int, int, int]], methods: Counter) -> List[Tuple[int, int, int]]:
    product = n * m
    dense = product >= DENSE_MIN_CELLS and len(edges) * 5 >= product
    dp_cells = n * (m + n)
    if dp_cells <= DP_CELL_LIMIT and (not dense or product < DENSE_MIN_CELLS):
        methods["hungarian_dp"] += 1
        return match_component_dp(n, m, edges)
    if dense and product <= SCIPY_CELL_LIMIT:
        result = match_component_scipy(n, m, edges)
        if result is not None:
            methods["scipy_linear_sum_assignment"] += 1
            return result
    methods["min_cost_max_flow"] += 1
    return match_component_flow(n, m, edges)


def match_chromosome(
    truths: Sequence[VCFRecord],
    calls: Sequence[VCFRecord],
    position_tolerance: int,
    size_ratio: Fraction,
    methods: Counter,
) -> List[Tuple[VCFRecord, VCFRecord, int]]:
    """Build qualifying candidate components and optimally match each component."""
    if not truths or not calls:
        return []
    truths = sorted(truths, key=record_sort_key)
    calls = sorted(calls, key=record_sort_key)
    call_positions = [call.pos for call in calls]
    union_find = UnionFind(len(truths) + len(calls))
    edges: List[Tuple[int, int, int]] = []

    ratio_numerator = size_ratio.numerator
    ratio_denominator = size_ratio.denominator
    for truth_index, truth in enumerate(truths):
        left = bisect.bisect_left(call_positions, truth.pos - position_tolerance)
        right = bisect.bisect_right(call_positions, truth.pos + position_tolerance)
        for call_index in range(left, right):
            call = calls[call_index]
            # abs(call/truth - 1) <= size_ratio, expressed exactly as integers.
            if abs(call.size - truth.size) * ratio_denominator > ratio_numerator * truth.size:
                continue
            error = abs(truth.pos - call.pos)
            edges.append((truth_index, call_index, error))
            union_find.union(truth_index, len(truths) + call_index)

    if not edges:
        return []
    components: Dict[int, dict] = {}
    for truth_index, call_index, error in edges:
        root = union_find.find(truth_index)
        component = components.setdefault(root, {"truths": [], "calls": [], "edges": []})
        component["truths"].append(truth_index)
        component["calls"].append(call_index)
        component["edges"].append((truth_index, call_index, error))

    matches: List[Tuple[VCFRecord, VCFRecord, int]] = []
    for component in components.values():
        truth_indices = sorted(set(component["truths"]))
        call_indices = sorted(set(component["calls"]))
        truth_local = {global_index: local_index for local_index, global_index in enumerate(truth_indices)}
        call_local = {global_index: local_index for local_index, global_index in enumerate(call_indices)}
        local_edges = [
            (truth_local[t], call_local[c], error)
            for t, c, error in component["edges"]
        ]
        local_matches = match_component(len(truth_indices), len(call_indices), local_edges, methods)
        for local_truth, local_call, error in local_matches:
            matches.append((truths[truth_indices[local_truth]], calls[call_indices[local_call]], error))
    return matches


def match_records(
    truths: Sequence[VCFRecord],
    calls: Sequence[VCFRecord],
    position_tolerance: int,
    size_ratio: Fraction,
) -> Tuple[List[Tuple[VCFRecord, VCFRecord, int]], Counter]:
    truth_by_chrom: Dict[str, List[VCFRecord]] = defaultdict(list)
    call_by_chrom: Dict[str, List[VCFRecord]] = defaultdict(list)
    for record in truths:
        truth_by_chrom[record.chrom].append(record)
    for record in calls:
        call_by_chrom[record.chrom].append(record)

    methods: Counter = Counter()
    matches: List[Tuple[VCFRecord, VCFRecord, int]] = []
    for chrom in sorted(set(truth_by_chrom) | set(call_by_chrom)):
        matches.extend(
            match_chromosome(
                truth_by_chrom.get(chrom, []),
                call_by_chrom.get(chrom, []),
                position_tolerance,
                size_ratio,
                methods,
            )
        )
    matches.sort(key=lambda item: (item[0].chrom, item[0].pos, item[0].uid, item[1].pos, item[1].uid))
    return matches, methods


def metric_block(
    truths: Sequence[VCFRecord],
    calls: Sequence[VCFRecord],
    matches: Sequence[Tuple[VCFRecord, VCFRecord, int]],
    globally_matched_calls: set,
) -> dict:
    matched_truths = {truth.uid for truth, _, _ in matches}
    tp = len(matches)
    fn = sum(truth.uid not in matched_truths for truth in truths)
    fp = sum(call.uid not in globally_matched_calls for call in calls)
    gt_concordant = sum(truth.gt_alleles == call.gt_alleles for truth, call, _ in matches)
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    gt_concordance = gt_concordant / tp if tp else 0.0
    return {
        "truth_records": len(truths),
        "call_records": len(calls),
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "gt_concordant": gt_concordant,
        "gt_discordant": tp - gt_concordant,
        "genotype_concordance": gt_concordance,
    }


def build_metrics(
    truths: Sequence[VCFRecord],
    calls: Sequence[VCFRecord],
    matches: Sequence[Tuple[VCFRecord, VCFRecord, int]],
    methods: Counter,
    truth_stats: ParseStats,
    call_stats: ParseStats,
    position_tolerance: int,
    size_ratio: Fraction,
    truth_path: str,
    calls_path: str,
) -> dict:
    globally_matched_calls = {call.uid for _, call, _ in matches}
    overall = metric_block(truths, calls, matches, globally_matched_calls)

    by_chromosome = {}
    for chrom in sorted({record.chrom for record in truths} | {record.chrom for record in calls}):
        chrom_truths = [record for record in truths if record.chrom == chrom]
        chrom_calls = [record for record in calls if record.chrom == chrom]
        chrom_matches = [match for match in matches if match[0].chrom == chrom]
        by_chromosome[chrom] = metric_block(chrom_truths, chrom_calls, chrom_matches, globally_matched_calls)

    by_size_bin = {}
    for bin_name in SIZE_BINS:
        bin_truths = [record for record in truths if size_bin(record.size) == bin_name]
        bin_calls = [record for record in calls if size_bin(record.size) == bin_name]
        bin_matches = [match for match in matches if size_bin(match[0].size) == bin_name]
        by_size_bin[bin_name] = metric_block(bin_truths, bin_calls, bin_matches, globally_matched_calls)

    truth_gts = sorted({record.gt for record in truths})
    call_gts = sorted({record.gt for record in calls})
    by_truth_gt = {}
    for gt in truth_gts:
        gt_truths = [record for record in truths if record.gt == gt]
        gt_calls = [record for record in calls if record.gt == gt]
        gt_matches = [match for match in matches if match[0].gt == gt]
        by_truth_gt[gt] = metric_block(gt_truths, gt_calls, gt_matches, globally_matched_calls)
    by_call_gt = {}
    for gt in call_gts:
        gt_calls = [record for record in calls if record.gt == gt]
        gt_matches = [match for match in matches if match[1].gt == gt]
        gt_concordant = sum(truth.gt_alleles == call.gt_alleles for truth, call, _ in gt_matches)
        tp = len(gt_matches)
        fp = sum(call.uid not in globally_matched_calls for call in gt_calls)
        by_call_gt[gt] = {
            "call_records": len(gt_calls),
            "tp": tp,
            "fp": fp,
            "precision": tp / (tp + fp) if tp + fp else 0.0,
            "gt_concordant": gt_concordant,
            "gt_discordant": tp - gt_concordant,
            "genotype_concordance": gt_concordant / tp if tp else 0.0,
        }
    gt_pairs = Counter(f"{truth.gt}->{call.gt}" for truth, call, _ in matches)

    return {
        "inputs": {"truth_vcf": truth_path, "calls_vcf": calls_path},
        "parameters": {
            "position_tolerance": position_tolerance,
            "size_ratio": float(size_ratio),
            "size_ratio_definition": "call_size / truth_size",
            "size_ratio_interval": [float(1 - size_ratio), float(1 + size_ratio)],
            "matching_objective": "maximum cardinality, then minimum total absolute POS error",
            "contig_normalization": "case-insensitive; remove leading chr; MT and M are aliases",
            "genotype_comparison": "canonical allele multisets; phase ignored; ploidy and missing alleles retained",
            "size_bins": {
                "<100": "0 < size < 100",
                "100-300": "100 <= size < 300",
                "300-1000": "300 <= size < 1000",
                "1000-10000": "1000 <= size <= 10000",
                ">10000": "size > 10000",
            },
        },
        "counts": overall,
        "metrics": {
            "precision": overall["precision"],
            "recall": overall["recall"],
            "f1": overall["f1"],
            "genotype_concordance": overall["genotype_concordance"],
        },
        "per_chromosome": by_chromosome,
        "per_size_bin": by_size_bin,
        "per_gt": {
            "by_truth_gt": by_truth_gt,
            "by_call_gt": by_call_gt,
            "matched_gt_pairs": dict(sorted(gt_pairs.items())),
        },
        "parse_stats": {"truth": truth_stats.as_dict(), "calls": call_stats.as_dict()},
        "matching_methods": dict(sorted(methods.items())),
    }


def write_tsv(path: str, header: Sequence[str], rows: Iterable[Sequence[object]]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def write_outputs(
    output_prefix: str,
    truths: Sequence[VCFRecord],
    calls: Sequence[VCFRecord],
    matches: Sequence[Tuple[VCFRecord, VCFRecord, int]],
    metrics: dict,
) -> List[str]:
    matched_truths = {truth.uid for truth, _, _ in matches}
    matched_calls = {call.uid for _, call, _ in matches}
    unmatched_truths = sorted((record for record in truths if record.uid not in matched_truths), key=record_sort_key)
    unmatched_calls = sorted((record for record in calls if record.uid not in matched_calls), key=record_sort_key)

    matched_path = output_prefix + ".matched.tsv"
    truth_path = output_prefix + ".unmatched_truth.tsv"
    calls_path = output_prefix + ".unmatched_calls.tsv"
    metrics_path = output_prefix + ".metrics.json"

    write_tsv(
        matched_path,
        (
            "chrom", "truth_chrom", "truth_id", "truth_pos", "truth_end", "truth_svlen", "truth_gt",
            "call_chrom", "call_id", "call_pos", "call_end", "call_svlen", "call_gt",
            "position_error", "size_ratio", "gt_concordant",
        ),
        (
            (
                truth.chrom, truth.original_chrom, truth.ident, truth.pos, truth.end, truth.size, truth.gt,
                call.original_chrom, call.ident, call.pos, call.end, call.size, call.gt,
                error, f"{call.size / truth.size:.6f}", str(truth.gt_alleles == call.gt_alleles).lower(),
            )
            for truth, call, error in matches
        ),
    )
    record_columns = ("chrom", "original_chrom", "id", "pos", "end", "svlen", "gt", "reason")
    write_tsv(
        truth_path,
        record_columns,
        (
            (record.chrom, record.original_chrom, record.ident, record.pos, record.end, record.size, record.gt, "no_qualifying_match")
            for record in unmatched_truths
        ),
    )
    write_tsv(
        calls_path,
        record_columns,
        (
            (record.chrom, record.original_chrom, record.ident, record.pos, record.end, record.size, record.gt, "no_qualifying_match")
            for record in unmatched_calls
        ),
    )
    with open(metrics_path, "w", encoding="utf-8") as handle:
        json.dump(metrics, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    return [matched_path, truth_path, calls_path, metrics_path]


def nonnegative_int(value: str) -> int:
    try:
        parsed = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be an integer") from exc
    if parsed < 0:
        raise argparse.ArgumentTypeError("must be nonnegative")
    return parsed


def size_ratio_value(value: str) -> Fraction:
    try:
        parsed = Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError("must be a number") from exc
    if parsed < 0 or parsed > 1:
        raise argparse.ArgumentTypeError("must be between 0 and 1 inclusive")
    return parsed


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Benchmark symbolic DEL calls using optimal one-to-one matching per chromosome.",
        epilog=(
            "Example: python3 -I benchmark_del.py truth.vcf calls.vcf --output-prefix results/del "
            "--position-tolerance 1000 --size-ratio 0.2"
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("truth_vcf", help="truth VCF (optionally gzip-compressed; sorting/header optional)")
    parser.add_argument("calls_vcf", help="call VCF (optionally gzip-compressed; sorting/header optional)")
    parser.add_argument("--output-prefix", required=True, help="prefix for .matched.tsv, .unmatched_truth.tsv, .unmatched_calls.tsv, and .metrics.json")
    parser.add_argument("--position-tolerance", type=nonnegative_int, default=1000, help="maximum absolute POS difference")
    parser.add_argument(
        "--size-ratio",
        type=size_ratio_value,
        default="0.2",
        metavar="RATIO",
        help="allowed relative size error; accepts call_size/truth_size in [1-RATIO, 1+RATIO]",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        truths, truth_stats = read_vcf(args.truth_vcf)
        calls, call_stats = read_vcf(args.calls_vcf)
        matches, methods = match_records(truths, calls, args.position_tolerance, args.size_ratio)
        metrics = build_metrics(
            truths,
            calls,
            matches,
            methods,
            truth_stats,
            call_stats,
            args.position_tolerance,
            args.size_ratio,
            str(Path(args.truth_vcf).resolve()),
            str(Path(args.calls_vcf).resolve()),
        )
        output_paths = write_outputs(args.output_prefix, truths, calls, matches, metrics)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"benchmark_del.py: error: {exc}", file=sys.stderr)
        return 1

    counts = metrics["counts"]
    values = metrics["metrics"]
    print(f"Truth DEL records: {counts['truth_records']}")
    print(f"Call DEL records: {counts['call_records']}")
    print(f"TP={counts['tp']} FP={counts['fp']} FN={counts['fn']}")
    print(f"Precision={values['precision']:.6f} Recall={values['recall']:.6f} F1={values['f1']:.6f}")
    print(f"Genotype concordance={values['genotype_concordance']:.6f} ({counts['gt_concordant']}/{counts['tp']})")
    for path in output_paths:
        print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
