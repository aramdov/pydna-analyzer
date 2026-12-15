"""Data models and enums for pharmacogenomics analysis."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class MetabolizerPhenotype(str, Enum):
    """Predicted metabolizer phenotype based on CPIC guidelines."""

    POOR = "Poor Metabolizer"
    INTERMEDIATE = "Intermediate Metabolizer"
    NORMAL = "Normal Metabolizer"
    RAPID = "Rapid Metabolizer"
    ULTRARAPID = "Ultrarapid Metabolizer"
    # VKORC1 sensitivity phenotypes
    HIGH_SENSITIVITY = "High Sensitivity"
    INTERMEDIATE_SENSITIVITY = "Intermediate Sensitivity"
    NORMAL_SENSITIVITY = "Normal Sensitivity"
    # COMT activity phenotypes
    HIGH_ACTIVITY = "High Activity"
    INTERMEDIATE_ACTIVITY = "Intermediate Activity"
    LOW_ACTIVITY = "Low Activity"


class CPICLevel(str, Enum):
    """CPIC recommendation strength level."""

    STRONG = "strong"
    MODERATE = "moderate"
    OPTIONAL = "optional"


@dataclass(frozen=True)
class StarAlleleDefinition:
    """Definition of a star allele by its defining SNPs."""

    name: str
    defining_snps: dict[str, str]  # rsid -> variant allele
    activity_score: float
    function: str  # e.g. "no function", "decreased function", "increased function"


@dataclass(frozen=True)
class GeneDefinition:
    """Definition of a pharmacogene with its star alleles and phenotype thresholds."""

    gene: str
    relevant_rsids: list[str]
    star_alleles: list[StarAlleleDefinition]
    is_single_snp_gene: bool
    phenotype_thresholds: dict[str, tuple[float, float]]  # phenotype -> (min_score, max_score)


@dataclass(frozen=True)
class DrugRecommendation:
    """CPIC-based drug recommendation for a gene-phenotype pair."""

    drug_name: str
    drug_class: str
    gene: str
    phenotype: MetabolizerPhenotype
    recommendation: str
    cpic_level: CPICLevel
    alternatives: list[str]


@dataclass
class GeneResult:
    """Result of pharmacogenomic analysis for a single gene."""

    gene: str
    diplotype: str
    phenotype: MetabolizerPhenotype
    activity_score: float | None
    snps_tested: int
    snps_missing: int
    drug_recommendations: list[DrugRecommendation]
    interpretation: str
    confidence: str  # "high", "moderate", "low"

    @property
    def is_actionable(self) -> bool:
        """Whether this result has clinically actionable drug recommendations."""
        return len(self.drug_recommendations) > 0 and self.phenotype not in (
            MetabolizerPhenotype.NORMAL,
            MetabolizerPhenotype.NORMAL_SENSITIVITY,
            MetabolizerPhenotype.HIGH_ACTIVITY,
        )


@dataclass
class PGxResult:
    """Complete pharmacogenomics analysis result."""

    gene_results: list[GeneResult]
    total_genes_tested: int
    total_snps_tested: int
    total_snps_missing: int

    @property
    def all_drug_recommendations(self) -> list[DrugRecommendation]:
        """All drug recommendations across all genes."""
        recs: list[DrugRecommendation] = []
        for result in self.gene_results:
            recs.extend(result.drug_recommendations)
        return recs

    @property
    def actionable_count(self) -> int:
        """Number of genes with actionable (non-normal) results."""
        return sum(1 for r in self.gene_results if r.is_actionable)

    @property
    def summary(self) -> str:
        """Human-readable summary of results."""
        return (
            f"Analyzed {self.total_genes_tested} pharmacogenes "
            f"({self.total_snps_tested} SNPs tested, {self.total_snps_missing} missing). "
            f"{self.actionable_count} gene(s) with actionable drug recommendations."
        )
