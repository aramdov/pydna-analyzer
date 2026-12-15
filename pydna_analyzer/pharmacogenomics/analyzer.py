"""Pharmacogenomics analyzer: star allele calling and drug response prediction."""

from __future__ import annotations

from pydna_analyzer.core.data_loader import DNADataset
from pydna_analyzer.core.genotypes import normalize_genotype, reverse_complement
from pydna_analyzer.pharmacogenomics.database import (
    COMT_PHENOTYPE_MAP,
    DRUG_RECOMMENDATIONS,
    GENE_DEFINITIONS,
    SNP_ALLELE_PAIRS,
    VKORC1_PHENOTYPE_MAP,
)
from pydna_analyzer.pharmacogenomics.models import (
    DrugRecommendation,
    GeneDefinition,
    GeneResult,
    MetabolizerPhenotype,
    PGxResult,
)


def _normalize_pgx_genotype(rsid: str, gt: str | None) -> str | None:
    """Normalize a PGx genotype, handling no-calls and unambiguous reverse-strand calls."""
    norm = normalize_genotype(gt)
    if norm is None:
        return None

    pair = SNP_ALLELE_PAIRS.get(rsid)
    if pair is None:
        return norm

    expected = {pair[0], pair[1]}
    if set(norm) <= expected:
        return norm

    comp = reverse_complement(norm)
    if comp is not None and set(comp) <= expected:
        return comp

    return norm


class PGxAnalyzer:
    """Pharmacogenomics analyzer for star allele calling and CPIC drug recommendations."""

    def __init__(
        self,
        gene_definitions: dict[str, GeneDefinition] | None = None,
        drug_recommendations: list[DrugRecommendation] | None = None,
    ) -> None:
        self.gene_definitions = (
            gene_definitions if gene_definitions is not None else GENE_DEFINITIONS
        )
        self.drug_recommendations = (
            drug_recommendations if drug_recommendations is not None else DRUG_RECOMMENDATIONS
        )

    def analyze(self, dataset: DNADataset) -> PGxResult:
        """Analyze all configured pharmacogenes against a DNA dataset."""
        gene_results: list[GeneResult] = []
        total_snps_tested = 0
        total_snps_missing = 0

        for _gene_name, gene_def in self.gene_definitions.items():
            result = self._analyze_gene(dataset, gene_def)
            gene_results.append(result)
            total_snps_tested += result.snps_tested
            total_snps_missing += result.snps_missing

        return PGxResult(
            gene_results=gene_results,
            total_genes_tested=len(gene_results),
            total_snps_tested=total_snps_tested,
            total_snps_missing=total_snps_missing,
        )

    def analyze_gene(self, dataset: DNADataset, gene: str) -> GeneResult | None:
        """Analyze a single gene."""
        gene_def = self.gene_definitions.get(gene)
        if gene_def is None:
            return None
        return self._analyze_gene(dataset, gene_def)

    def _analyze_gene(self, dataset: DNADataset, gene_def: GeneDefinition) -> GeneResult:
        """Analyze a single gene definition against the dataset."""
        genotypes: dict[str, str | None] = {}
        snps_tested = 0
        snps_missing = 0

        for rsid in gene_def.relevant_rsids:
            gt = _normalize_pgx_genotype(rsid, dataset.get_genotype(rsid))
            genotypes[rsid] = gt
            if gt is not None:
                snps_tested += 1
            else:
                snps_missing += 1

        if gene_def.is_single_snp_gene:
            return self._analyze_single_snp_gene(gene_def, genotypes, snps_tested, snps_missing)
        return self._analyze_multi_snp_gene(gene_def, genotypes, snps_tested, snps_missing)

    def _analyze_single_snp_gene(
        self,
        gene_def: GeneDefinition,
        genotypes: dict[str, str | None],
        snps_tested: int,
        snps_missing: int,
    ) -> GeneResult:
        """Analyze a single-SNP gene (VKORC1, COMT) using direct genotype mapping."""
        rsid = gene_def.relevant_rsids[0]
        gt = genotypes.get(rsid)

        if gene_def.gene == "VKORC1":
            phenotype_map = VKORC1_PHENOTYPE_MAP
            default_phenotype = MetabolizerPhenotype.NORMAL_SENSITIVITY
        else:  # COMT
            phenotype_map = COMT_PHENOTYPE_MAP
            default_phenotype = MetabolizerPhenotype.HIGH_ACTIVITY

        if gt is None:
            phenotype = default_phenotype
            diplotype = "Unknown"
            confidence = "low"
            interpretation = (
                f"{gene_def.gene}: SNP {rsid} not found in dataset. "
                "Assuming normal/wild-type."
            )
        else:
            phenotype = phenotype_map.get(gt, default_phenotype)
            diplotype = gt
            confidence = "high"
            interpretation = f"{gene_def.gene} genotype {gt}: {phenotype.value}."

        drug_recs = self._get_drug_recommendations(gene_def.gene, phenotype)

        return GeneResult(
            gene=gene_def.gene,
            diplotype=diplotype,
            phenotype=phenotype,
            activity_score=None,
            snps_tested=snps_tested,
            snps_missing=snps_missing,
            drug_recommendations=drug_recs,
            interpretation=interpretation,
            confidence=confidence,
        )

    def _analyze_multi_snp_gene(
        self,
        gene_def: GeneDefinition,
        genotypes: dict[str, str | None],
        snps_tested: int,
        snps_missing: int,
    ) -> GeneResult:
        """Analyze a multi-SNP gene using star allele calling."""
        allele1, allele2 = self._call_diplotype(gene_def, genotypes)

        score1 = self._allele_activity_score(gene_def, allele1)
        score2 = self._allele_activity_score(gene_def, allele2)
        activity_score = score1 + score2

        phenotype = self._score_to_phenotype(gene_def, activity_score)

        if snps_missing == 0:
            confidence = "high"
        elif snps_missing < len(gene_def.relevant_rsids):
            confidence = "moderate"
        else:
            confidence = "low"

        diplotype_str = f"{allele1}/{allele2}"

        interpretation = (
            f"{gene_def.gene} {diplotype_str}: {phenotype.value} "
            f"(activity score {activity_score:.1f})."
        )
        if gene_def.gene == "TPMT" and diplotype_str == "*1/*3A":
            interpretation += (
                " Note: Unphased double heterozygosity (rs1800460 + rs1142345) is called "
                "as *1/*3A (most common); rare *3B/*3C in trans cannot be excluded without phasing."
            )
        if snps_missing > 0:
            interpretation += (
                f" Note: {snps_missing} of {len(gene_def.relevant_rsids)} "
                "SNPs not found in dataset."
            )

        drug_recs = self._get_drug_recommendations(gene_def.gene, phenotype)

        return GeneResult(
            gene=gene_def.gene,
            diplotype=diplotype_str,
            phenotype=phenotype,
            activity_score=activity_score,
            snps_tested=snps_tested,
            snps_missing=snps_missing,
            drug_recommendations=drug_recs,
            interpretation=interpretation,
            confidence=confidence,
        )

    def _call_diplotype(
        self,
        gene_def: GeneDefinition,
        genotypes: dict[str, str | None],
    ) -> tuple[str, str]:
        """Call diplotype from observed genotypes (multi-SNP haplotypes matched first)."""
        remaining_counts: dict[tuple[str, str], int] = {}
        for star_allele in gene_def.star_alleles:
            for rsid, variant_allele in star_allele.defining_snps.items():
                key = (rsid, variant_allele)
                if key not in remaining_counts:
                    gt = genotypes.get(rsid)
                    if gt is None:
                        remaining_counts[key] = 0
                    else:
                        remaining_counts[key] = sum(1 for base in gt[:2] if base == variant_allele)

        variant_alleles_found: list[str] = []
        ordered_alleles = sorted(
            gene_def.star_alleles,
            key=lambda sa: len(sa.defining_snps),
            reverse=True,
        )

        for star_allele in ordered_alleles:
            if not star_allele.defining_snps:
                continue
            copies = min(
                remaining_counts.get((rsid, alt), 0)
                for rsid, alt in star_allele.defining_snps.items()
            )
            if copies > 0:
                for _ in range(copies):
                    variant_alleles_found.append(star_allele.name)
                for rsid, alt in star_allele.defining_snps.items():
                    remaining_counts[(rsid, alt)] -= copies

        if len(variant_alleles_found) == 0:
            return ("*1", "*1")
        if len(variant_alleles_found) == 1:
            return ("*1", variant_alleles_found[0])
        return (variant_alleles_found[0], variant_alleles_found[1])

    def _allele_activity_score(self, gene_def: GeneDefinition, allele_name: str) -> float:
        """Get the activity score for a star allele. *1 (wild-type) = 1.0."""
        if allele_name == "*1":
            return 1.0
        for star_allele in gene_def.star_alleles:
            if star_allele.name == allele_name:
                return star_allele.activity_score
        return 1.0

    def _score_to_phenotype(
        self, gene_def: GeneDefinition, activity_score: float
    ) -> MetabolizerPhenotype:
        """Map activity score to phenotype using gene-specific thresholds."""
        for phenotype_value, (min_score, max_score) in gene_def.phenotype_thresholds.items():
            if min_score <= activity_score <= max_score:
                return MetabolizerPhenotype(phenotype_value)
        return MetabolizerPhenotype.NORMAL

    def _get_drug_recommendations(
        self, gene: str, phenotype: MetabolizerPhenotype
    ) -> list[DrugRecommendation]:
        """Look up drug recommendations for a gene-phenotype pair."""
        return [
            rec
            for rec in self.drug_recommendations
            if rec.gene == gene and rec.phenotype == phenotype
        ]
