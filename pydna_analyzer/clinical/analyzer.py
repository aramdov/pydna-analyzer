"""
Clinical variant analyzer.

Analyzes DNA data for clinically significant variants and generates
annotated results with risk assessments and recommendations.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from pydna_analyzer.clinical.apoe import APOEResult, determine_apoe_from_dataset
from pydna_analyzer.clinical.variants import (
    CLINICAL_VARIANTS,
    Category,
    ClinicalVariant,
    EvidenceLevel,
    GenotypeInfo,
    RiskLevel,
)
from pydna_analyzer.core.data_loader import DNADataset
from pydna_analyzer.core.genotypes import normalize_genotype, reverse_complement


@dataclass
class VariantResult:
    """Result of analyzing a single variant."""

    rsid: str
    gene: str
    name: str
    category: Category
    genotype: str
    matched_genotype: str | None
    risk_level: RiskLevel
    risk_allele: str
    description: str
    effect: str
    evidence: EvidenceLevel
    interventions: list[str]
    chromosome: str
    position: int

    # Gene interaction info
    has_interactions: bool = False
    interaction_notes: list[str] = field(default_factory=list)


@dataclass
class AnalysisResult:
    """Complete analysis result."""

    source_file: str
    snp_count: int
    variants_analyzed: int
    variants_found: int

    apoe_status: APOEResult | None
    variant_results: list[VariantResult]

    # Categorized results
    high_priority: list[VariantResult] = field(default_factory=list)
    moderate_priority: list[VariantResult] = field(default_factory=list)
    low_priority: list[VariantResult] = field(default_factory=list)

    # By category
    by_category: dict[Category, list[VariantResult]] = field(default_factory=dict)

    # Gene interactions detected
    gene_interactions: list[dict[str, Any]] = field(default_factory=list)


class ClinicalAnalyzer:
    """
    Analyze DNA data for clinically significant variants.

    Example:
        >>> from pydna_analyzer import load_dna_data, ClinicalAnalyzer
        >>> data = load_dna_data("AncestryDNA.txt")
        >>> analyzer = ClinicalAnalyzer()
        >>> result = analyzer.analyze(data)
        >>> print(f"Found {result.variants_found} clinical variants")
    """

    def __init__(self, include_low_evidence: bool = True) -> None:
        """
        Initialize the analyzer.

        Args:
            include_low_evidence: Include variants with limited evidence
        """
        self.include_low_evidence = include_low_evidence

    def analyze(self, dataset: DNADataset) -> AnalysisResult:
        """
        Analyze a DNA dataset for clinical variants.

        Args:
            dataset: DNADataset to analyze

        Returns:
            AnalysisResult with all findings
        """
        matched_df = dataset.filter_by_rsids(list(CLINICAL_VARIANTS.keys()))
        variant_rows: dict[str, tuple[str, str, int]] = {}
        if not matched_df.empty:
            dedup = matched_df.drop_duplicates(subset="rsid", keep="first")
            for row in dedup.itertuples(index=False):
                variant_rows[str(row.rsid)] = (
                    str(row.genotype),
                    str(row.chromosome),
                    int(row.position),
                )

        variant_results: list[VariantResult] = []

        for rsid, variant in CLINICAL_VARIANTS.items():
            row_data = variant_rows.get(rsid)
            if row_data is None:
                continue

            if not self.include_low_evidence and variant.evidence == EvidenceLevel.LIMITED:
                continue

            raw_genotype, chromosome, position = row_data
            normalized = normalize_genotype(raw_genotype)

            if normalized is None:
                interpretation = None
                description = "No-call or unreadable genotype"
            else:
                interpretation = self._match_genotype(normalized, variant)
                description = (
                    interpretation[1].description
                    if interpretation
                    else "Genotype not in database"
                )

            result = VariantResult(
                rsid=rsid,
                gene=variant.gene,
                name=variant.name,
                category=variant.category,
                genotype=raw_genotype,
                matched_genotype=interpretation[0] if interpretation else None,
                risk_level=interpretation[1].risk if interpretation else RiskLevel.UNKNOWN,
                risk_allele=variant.risk_allele,
                description=description,
                effect=variant.effect,
                evidence=variant.evidence,
                interventions=variant.interventions,
                chromosome=chromosome,
                position=position,
                has_interactions=variant.interacts_with is not None,
            )
            variant_results.append(result)

        apoe_status = determine_apoe_from_dataset(dataset)

        high_priority: list[VariantResult] = []
        moderate_priority: list[VariantResult] = []
        low_priority: list[VariantResult] = []
        by_category: dict[Category, list[VariantResult]] = {}

        for r in variant_results:
            if r.risk_level in [RiskLevel.HIGH, RiskLevel.ELEVATED]:
                high_priority.append(r)
            elif r.risk_level == RiskLevel.MODERATE:
                moderate_priority.append(r)
            else:
                low_priority.append(r)

            if r.category not in by_category:
                by_category[r.category] = []
            by_category[r.category].append(r)

        high_priority.sort(key=lambda x: (x.evidence != EvidenceLevel.STRONG, x.category.value))
        moderate_priority.sort(key=lambda x: (x.evidence != EvidenceLevel.STRONG, x.category.value))

        gene_interactions = self._detect_interactions(variant_results)

        for interaction in gene_interactions:
            for r in variant_results:
                if r.rsid in interaction["rsids"]:
                    r.interaction_notes.append(interaction["note"])

        return AnalysisResult(
            source_file=dataset.source_file,
            snp_count=dataset.snp_count,
            variants_analyzed=len(CLINICAL_VARIANTS),
            variants_found=len(variant_results),
            apoe_status=apoe_status,
            variant_results=variant_results,
            high_priority=high_priority,
            moderate_priority=moderate_priority,
            low_priority=low_priority,
            by_category=by_category,
            gene_interactions=gene_interactions,
        )

    def _is_palindromic_variant(self, variant: ClinicalVariant) -> bool:
        """Return True if a variant's curated alleles are palindromic (A/T or C/G)."""
        alleles = {ch.upper() for gt in variant.genotypes for ch in gt}
        return alleles in ({"A", "T"}, {"C", "G"})

    def _match_genotype(
        self,
        genotype: str,
        variant: ClinicalVariant,
    ) -> tuple[str, GenotypeInfo] | None:
        """Match a genotype to the variant's known genotypes."""
        allow_complement = not self._is_palindromic_variant(variant)
        for candidate in self._genotype_candidates(genotype, allow_complement=allow_complement):
            if candidate in variant.genotypes:
                return (candidate, variant.genotypes[candidate])

        return None

    def _genotype_candidates(
        self,
        genotype: str,
        *,
        allow_complement: bool = True,
    ) -> list[str]:
        """Generate normalized genotype candidates, optionally including reverse complements."""
        candidates: list[str] = []
        seen: set[str] = set()

        def add(candidate: str) -> None:
            if candidate and candidate not in seen:
                seen.add(candidate)
                candidates.append(candidate)

        add(genotype)
        add(genotype[::-1])
        add("".join(sorted(genotype)))

        if allow_complement:
            complemented = reverse_complement(genotype)
            if complemented is not None:
                add(complemented)
                add(complemented[::-1])
                add("".join(sorted(complemented)))

        return candidates

    def _detect_interactions(self, results: list[VariantResult]) -> list[dict[str, Any]]:
        """Detect known gene-gene interactions in results."""
        interactions: list[dict[str, Any]] = []
        analyzed_pairs: set[tuple[str, ...]] = set()

        for r in results:
            if not r.has_interactions:
                continue

            variant = CLINICAL_VARIANTS.get(r.rsid)
            if not variant or not variant.interacts_with:
                continue

            for interacting_rsid in variant.interacts_with:
                pair = tuple(sorted([r.rsid, interacting_rsid]))
                if pair in analyzed_pairs:
                    continue
                analyzed_pairs.add(pair)

                interacting_result = next(
                    (x for x in results if x.rsid == interacting_rsid), None
                )
                if not interacting_result:
                    continue

                interaction = self._analyze_interaction(r, interacting_result, variant)
                if interaction:
                    interactions.append(interaction)

        return interactions

    def _analyze_interaction(
        self,
        result1: VariantResult,
        result2: VariantResult,
        variant1: ClinicalVariant,
    ) -> dict[str, Any] | None:
        """Analyze a specific gene-gene interaction."""
        if (
            result1.gene == "MTHFR"
            and result2.gene == "MTHFR"
            and result1.risk_level in [RiskLevel.MODERATE, RiskLevel.ELEVATED]
            and result2.risk_level in [RiskLevel.MODERATE, RiskLevel.ELEVATED, RiskLevel.LOW]
        ):
            return {
                "type": "compound_heterozygosity",
                "genes": ["MTHFR"],
                "rsids": [result1.rsid, result2.rsid],
                "severity": "elevated",
                "note": (
                    f"Compound heterozygosity detected: {result1.name} ({result1.genotype}) + "
                    f"{result2.name} ({result2.genotype}). This combination significantly reduces "
                    "MTHFR enzyme activity. Methylfolate supplementation strongly recommended."
                ),
                "recommendations": [
                    "Methylfolate (L-methylfolate) supplementation",
                    "Avoid folic acid supplements (use methylfolate instead)",
                    "Monitor homocysteine levels",
                    "B12 (methylcobalamin) co-supplementation",
                ],
            }

        if result1.gene == "APOE" and result2.gene == "APOE":
            return None

        if variant1.interaction_effect:
            return {
                "type": "gene_interaction",
                "genes": [result1.gene, result2.gene],
                "rsids": [result1.rsid, result2.rsid],
                "severity": "moderate",
                "note": variant1.interaction_effect,
                "recommendations": list(set(result1.interventions + result2.interventions)),
            }

        return None
