"""Shared genotype normalization and strand-handling utilities."""

from __future__ import annotations

NO_CALL_GENOTYPES: frozenset[str] = frozenset(
    {"--", "00", "NC", "NN", "??", ".", "./.", ".|.", "", "-"}
)

COMPLEMENT_MAP: dict[str, str] = {"A": "T", "T": "A", "C": "G", "G": "C"}

_INVALID_CALL_CHARS: frozenset[str] = frozenset({"?", "-", "0", "."})


def normalize_genotype(genotype: str | None) -> str | None:
    """Normalize a genotype string, returning None for missing or no-call values."""
    if genotype is None:
        return None
    cleaned = genotype.strip().upper()
    if not cleaned or cleaned in NO_CALL_GENOTYPES:
        return None
    if any(ch in _INVALID_CALL_CHARS for ch in cleaned):
        return None
    return cleaned


def is_valid_genotype(genotype: str | None) -> bool:
    """Return True if genotype represents a valid called genotype."""
    return normalize_genotype(genotype) is not None


def reverse_complement(genotype: str) -> str | None:
    """Return the complemented nucleotide sequence for standard A/C/G/T calls."""
    try:
        return "".join(COMPLEMENT_MAP[base] for base in genotype.upper())
    except KeyError:
        return None


def is_palindromic(allele1: str, allele2: str) -> bool:
    """Return True if an allele pair is palindromic (A/T or C/G)."""
    return {allele1.upper(), allele2.upper()} in ({"A", "T"}, {"C", "G"})
