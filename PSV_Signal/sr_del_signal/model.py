"""Schema-neutral deletion signals returned by the DEL short-read module."""
from dataclasses import dataclass, asdict
from typing import Optional


@dataclass(frozen=True)
class DeletionSignal:
    """One deletion call using 0-based, half-open coordinates.

    ``start`` and ``end`` are reference coordinates. ``gt`` is a two-element
    tuple of allele indexes, for example ``(0, 1)`` or ``(1, 1)``.
    """

    chrom: str
    start: int
    end: int
    gt: tuple[int, int]
    support: int
    split: int
    cigar: int
    pair: int
    mapq: float
    flank_depth: float
    center_depth: float
    allele_fraction: float
    filter: str
    qual: float

    @property
    def size(self) -> int:
        return self.end - self.start

    @property
    def svtype(self) -> str:
        return "DEL"

    @property
    def vcf_pos(self) -> int:
        """1-based anchor base immediately before the deletion."""
        return max(1, self.start)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class DeletionResult:
    signals: list[DeletionSignal]
    vcf_path: str
    evidence_path: str
    depth_path: str
    summary: dict

    def __len__(self) -> int:
        return len(self.signals)
