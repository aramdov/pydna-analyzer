"""Typed Pydantic response models for the PyDNA Analyzer REST API."""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel


class HealthResponse(BaseModel):
    """Health check response."""

    status: str
    version: str


class InfoResponse(BaseModel):
    """Basic metadata about a loaded DNA file."""

    format: str
    source_file: str
    snp_count: int


class VariantSummary(BaseModel):
    """Summary entry for a curated clinical variant."""

    rsid: str
    gene: str
    name: str
    category: str
    evidence: str
    risk_allele: str


class VariantsListResponse(BaseModel):
    """List of all curated clinical variants."""

    variants: list[VariantSummary]
    total: int


class VariantResultResponse(BaseModel):
    """Serialized clinical variant finding."""

    rsid: str
    gene: str
    name: str
    category: str
    genotype: str
    matched_genotype: str | None = None
    risk_level: str
    risk_allele: str
    description: str
    effect: str
    evidence: str
    interventions: list[str]
    chromosome: str
    position: int
    has_interactions: bool = False
    interaction_notes: list[str] = []


class APOEResultResponse(BaseModel):
    """Serialized APOE genotyping result."""

    genotype: str
    allele1: str
    allele2: str
    rs429358_genotype: str | None = None
    rs7412_genotype: str | None = None
    risk_category: str
    interpretation: str
    recommendations: list[str]
    has_e4: bool
    is_e4_homozygous: bool
    has_e2: bool


class AnalyzeResponse(BaseModel):
    """Clinical variant analysis response."""

    source_file: str
    snp_count: int
    variants_analyzed: int
    variants_found: int
    apoe_status: APOEResultResponse | None = None
    variant_results: list[VariantResultResponse]
    high_priority: list[VariantResultResponse]
    moderate_priority: list[VariantResultResponse]
    low_priority: list[VariantResultResponse]
    by_category: dict[str, list[VariantResultResponse]]
    gene_interactions: list[dict[str, Any]]


class DrugRecommendationResponse(BaseModel):
    """CPIC drug recommendation entry."""

    drug: str
    drug_class: str
    recommendation: str
    cpic_level: str
    alternatives: list[str]


class GeneResultResponse(BaseModel):
    """Pharmacogenomics result for a single gene."""

    gene: str
    diplotype: str
    phenotype: str
    activity_score: float | None = None
    confidence: str
    snps_tested: int
    snps_missing: int
    interpretation: str
    drug_recommendations: list[DrugRecommendationResponse]


class PGxResponse(BaseModel):
    """Pharmacogenomics analysis response."""

    gene_results: list[GeneResultResponse]
    summary: str
    actionable_count: int


class PRSResponse(BaseModel):
    """Polygenic risk score response."""

    score_name: str
    raw_score: float
    normalized_score: float | None = None
    percentile: float | None = None
    risk_category: str
    snps_used: int
    snps_available: int
    coverage: float
    interpretation: str


class PopulationResponse(BaseModel):
    """Single population proportion with confidence interval."""

    population: str
    region: str
    proportion: float
    confidence_low: float
    confidence_high: float


class AncestryResponse(BaseModel):
    """Experimental ancestry approximation response."""

    populations: list[PopulationResponse]
    regions: dict[str, float]
    snps_used: int
    snps_available: int
    coverage: float
    convergence: bool
    experimental: bool
    disclaimer: str
    interpretation: str


class FullReportResponse(BaseModel):
    """Unified full-genome analysis response."""

    clinical: AnalyzeResponse
    pharmacogenomics: PGxResponse | None = None
    ancestry: AncestryResponse | None = None
    prs: PRSResponse | None = None
