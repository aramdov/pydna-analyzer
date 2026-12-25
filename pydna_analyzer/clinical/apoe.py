"""
APOE genotype determination from rs429358 and rs7412.

APOE alleles:
- e2: rs429358=T, rs7412=T (protective for Alzheimer's)
- e3: rs429358=T, rs7412=C (most common, neutral)
- e4: rs429358=C, rs7412=C (risk for Alzheimer's and cardiovascular disease)
"""

from __future__ import annotations

from enum import StrEnum
from typing import TYPE_CHECKING, TypedDict

from pydantic import BaseModel

from pydna_analyzer.core.genotypes import normalize_genotype, reverse_complement

if TYPE_CHECKING:
    from pydna_analyzer.core.data_loader import DNADataset


class APOEAllele(StrEnum):
    """APOE allele types."""

    E2 = "e2"
    E3 = "e3"
    E4 = "e4"
    UNKNOWN = "unknown"


class _APOEInterpretation(TypedDict):
    risk: str
    interpretation: str
    recommendations: list[str]


class APOEResult(BaseModel):
    """APOE genotype determination result."""

    genotype: str  # e.g., "e3/e4"
    allele1: APOEAllele
    allele2: APOEAllele
    rs429358_genotype: str | None
    rs7412_genotype: str | None
    risk_category: str
    interpretation: str
    recommendations: list[str]

    @property
    def has_e4(self) -> bool:
        """Check if genotype contains e4 allele."""
        return self.allele1 == APOEAllele.E4 or self.allele2 == APOEAllele.E4

    @property
    def is_e4_homozygous(self) -> bool:
        """Check if homozygous for e4."""
        return self.allele1 == APOEAllele.E4 and self.allele2 == APOEAllele.E4

    @property
    def has_e2(self) -> bool:
        """Check if genotype contains e2 allele."""
        return self.allele1 == APOEAllele.E2 or self.allele2 == APOEAllele.E2


# Canonical unphased diploid (sorted rs429358, sorted rs7412) -> (allele1, allele2)
_UNPHASED_APOE_TABLE: dict[tuple[str, str], tuple[APOEAllele, APOEAllele]] = {
    ("TT", "TT"): (APOEAllele.E2, APOEAllele.E2),
    ("TT", "CT"): (APOEAllele.E2, APOEAllele.E3),
    ("TT", "CC"): (APOEAllele.E3, APOEAllele.E3),
    ("CT", "CT"): (APOEAllele.E2, APOEAllele.E4),
    ("CT", "CC"): (APOEAllele.E3, APOEAllele.E4),
    ("CC", "CC"): (APOEAllele.E4, APOEAllele.E4),
    # Rare e1 (rs429358=C, rs7412=T) combinations
    ("CT", "TT"): (APOEAllele.E2, APOEAllele.UNKNOWN),
    ("CC", "CT"): (APOEAllele.E4, APOEAllele.UNKNOWN),
    ("CC", "TT"): (APOEAllele.UNKNOWN, APOEAllele.UNKNOWN),
}

_DEFAULT_INTERPRETATION: _APOEInterpretation = {
    "risk": "unknown",
    "interpretation": "Unable to determine risk profile (rare or ambiguous APOE allele combination).",
    "recommendations": ["Consult genetic counselor"],
}

# APOE risk interpretations
APOE_INTERPRETATIONS: dict[str, _APOEInterpretation] = {
    "e2/e2": {
        "risk": "reduced",
        "interpretation": "Protective genotype for Alzheimer's disease. Slightly increased risk for type III hyperlipoproteinemia.",
        "recommendations": [
            "Monitor lipid levels annually",
            "Standard cardiovascular care",
            "Generally protective cognitive profile",
        ],
    },
    "e2/e3": {
        "risk": "reduced",
        "interpretation": "Below average risk for Alzheimer's disease due to e2 allele.",
        "recommendations": [
            "Standard preventive care",
            "Maintain healthy lifestyle",
        ],
    },
    "e2/e4": {
        "risk": "average",
        "interpretation": (
            "Mixed genotype - e2 may partially offset e4 risk. Overall near-average risk. "
            "Note: Unphased CT/CT data is >99% likely e2/e4 (rare e1/e3 phasing cannot be ruled out without phasing)."
        ),
        "recommendations": [
            "Regular cardiovascular monitoring",
            "Brain-healthy lifestyle recommended",
            "Discuss with healthcare provider",
        ],
    },
    "e3/e3": {
        "risk": "average",
        "interpretation": "Most common genotype (60-70% of population). Average baseline risk for Alzheimer's and cardiovascular disease.",
        "recommendations": [
            "Standard preventive care",
            "Healthy diet and exercise",
        ],
    },
    "e3/e4": {
        "risk": "elevated",
        "interpretation": "One e4 allele increases Alzheimer's risk ~2-3x compared to e3/e3. Also elevated cardiovascular risk.",
        "recommendations": [
            "Regular cognitive screening after age 50",
            "Mediterranean/MIND diet recommended",
            "Regular cardiovascular monitoring",
            "Consider omega-3 supplementation",
            "Prioritize quality sleep and exercise",
        ],
    },
    "e4/e4": {
        "risk": "high",
        "interpretation": "Highest genetic risk for late-onset Alzheimer's (~8-12x increased). Significant cardiovascular implications.",
        "recommendations": [
            "Consider genetic counseling",
            "Proactive cognitive health measures",
            "Mediterranean/MIND diet strongly recommended",
            "Regular cognitive and cardiovascular screening",
            "Discuss risk reduction strategies with specialist",
            "Exercise and sleep optimization critical",
        ],
    },
}


def _normalize_apoe_snp(genotype: str | None) -> str | None:
    """Normalize an APOE SNP genotype (rs429358 or rs7412) to sorted forward-strand C/T calls."""
    norm = normalize_genotype(genotype)
    if norm is None or len(norm) != 2:
        return None

    bases = set(norm)
    if bases <= {"C", "T"}:
        forward = norm
    elif bases <= {"A", "G"}:
        comp = reverse_complement(norm)
        if comp is None:
            return None
        forward = comp
    else:
        return None

    return "".join(sorted(forward))


def determine_apoe_status(
    rs429358_genotype: str | None,
    rs7412_genotype: str | None,
) -> APOEResult | None:
    """
    Determine APOE genotype from unphased rs429358 and rs7412 genotypes.

    Args:
        rs429358_genotype: Genotype at rs429358 (e.g., "TC", "TT", "CC")
        rs7412_genotype: Genotype at rs7412 (e.g., "CT", "CC", "TT")

    Returns:
        APOEResult with full interpretation, or None if insufficient/no-call data
    """
    norm_429358 = _normalize_apoe_snp(rs429358_genotype)
    norm_7412 = _normalize_apoe_snp(rs7412_genotype)
    if norm_429358 is None or norm_7412 is None:
        return None

    allele1, allele2 = _UNPHASED_APOE_TABLE.get(
        (norm_429358, norm_7412),
        (APOEAllele.UNKNOWN, APOEAllele.UNKNOWN),
    )

    genotype = f"{allele1.value}/{allele2.value}"
    interp = APOE_INTERPRETATIONS.get(genotype, _DEFAULT_INTERPRETATION)

    return APOEResult(
        genotype=genotype,
        allele1=allele1,
        allele2=allele2,
        rs429358_genotype=rs429358_genotype,
        rs7412_genotype=rs7412_genotype,
        risk_category=interp["risk"],
        interpretation=interp["interpretation"],
        recommendations=interp["recommendations"],
    )


def determine_apoe_from_dataset(dataset: DNADataset) -> APOEResult | None:
    """
    Determine APOE status from a DNADataset.

    Args:
        dataset: DNADataset containing genotype data

    Returns:
        APOEResult or None if rs429358/rs7412 not found
    """
    rs429358 = dataset.get_genotype("rs429358")
    rs7412 = dataset.get_genotype("rs7412")

    return determine_apoe_status(rs429358, rs7412)
