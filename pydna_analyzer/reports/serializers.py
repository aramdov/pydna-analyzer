"""Unified JSON serialization helpers for CLI, reports, and REST API."""

from __future__ import annotations

from datetime import datetime
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from pydna_analyzer.ancestry.estimator import AncestryResult
    from pydna_analyzer.clinical.analyzer import AnalysisResult, VariantResult
    from pydna_analyzer.clinical.apoe import APOEResult
    from pydna_analyzer.pharmacogenomics.models import PGxResult
    from pydna_analyzer.polygenic import PRSResult

ANCESTRY_DISCLAIMER = (
    "This ancestry output is experimental and based on a simplified "
    "reference panel. It may be inaccurate and is not comparable to "
    "commercial ancestry services."
)


def serialize_variant(v: VariantResult) -> dict[str, Any]:
    """Serialize a VariantResult dataclass to a JSON-safe dict."""
    return {
        "rsid": v.rsid,
        "gene": v.gene,
        "name": v.name,
        "category": v.category.value,
        "genotype": v.genotype,
        "matched_genotype": v.matched_genotype,
        "risk_level": v.risk_level.value,
        "risk_allele": v.risk_allele,
        "description": v.description,
        "effect": v.effect,
        "evidence": v.evidence.value,
        "interventions": v.interventions,
        "chromosome": v.chromosome,
        "position": v.position,
        "has_interactions": v.has_interactions,
        "interaction_notes": v.interaction_notes,
    }


def serialize_apoe(apoe: APOEResult | None) -> dict[str, Any] | None:
    """Serialize an APOEResult model to a JSON-safe dict."""
    if apoe is None:
        return None
    return {
        "genotype": apoe.genotype,
        "allele1": apoe.allele1.value,
        "allele2": apoe.allele2.value,
        "rs429358_genotype": apoe.rs429358_genotype,
        "rs7412_genotype": apoe.rs7412_genotype,
        "risk_category": apoe.risk_category,
        "interpretation": apoe.interpretation,
        "recommendations": apoe.recommendations,
        "has_e4": apoe.has_e4,
        "is_e4_homozygous": apoe.is_e4_homozygous,
        "has_e2": apoe.has_e2,
    }


def serialize_analysis_result(result: AnalysisResult) -> dict[str, Any]:
    """Serialize an AnalysisResult for API responses."""
    return {
        "source_file": result.source_file,
        "snp_count": result.snp_count,
        "variants_analyzed": result.variants_analyzed,
        "variants_found": result.variants_found,
        "apoe_status": serialize_apoe(result.apoe_status),
        "variant_results": [serialize_variant(v) for v in result.variant_results],
        "high_priority": [serialize_variant(v) for v in result.high_priority],
        "moderate_priority": [serialize_variant(v) for v in result.moderate_priority],
        "low_priority": [serialize_variant(v) for v in result.low_priority],
        "by_category": {
            cat.value: [serialize_variant(v) for v in variants]
            for cat, variants in result.by_category.items()
        },
        "gene_interactions": result.gene_interactions,
    }


def serialize_pgx_result(result: PGxResult) -> dict[str, Any]:
    """Serialize a PGxResult dataclass to a JSON-safe dict."""
    return {
        "gene_results": [
            {
                "gene": gr.gene,
                "diplotype": gr.diplotype,
                "phenotype": gr.phenotype.value,
                "activity_score": gr.activity_score,
                "confidence": gr.confidence,
                "snps_tested": gr.snps_tested,
                "snps_missing": gr.snps_missing,
                "interpretation": gr.interpretation,
                "drug_recommendations": [
                    {
                        "drug": dr.drug_name,
                        "drug_class": dr.drug_class,
                        "recommendation": dr.recommendation,
                        "cpic_level": dr.cpic_level.value,
                        "alternatives": dr.alternatives,
                    }
                    for dr in gr.drug_recommendations
                ],
            }
            for gr in result.gene_results
        ],
        "summary": result.summary,
        "actionable_count": result.actionable_count,
    }


def serialize_prs_result(result: PRSResult) -> dict[str, Any]:
    """Serialize a PRSResult dataclass to a JSON-safe dict."""
    return {
        "score_name": result.score_name,
        "raw_score": result.raw_score,
        "normalized_score": result.normalized_score,
        "percentile": result.percentile,
        "risk_category": result.risk_category,
        "snps_used": result.snps_used,
        "snps_available": result.snps_available,
        "coverage": result.coverage,
        "interpretation": result.interpretation,
    }


def serialize_ancestry_result(result: AncestryResult) -> dict[str, Any]:
    """Serialize an AncestryResult dataclass to a JSON-safe dict."""
    return {
        "populations": [
            {
                "population": p.population,
                "region": p.region,
                "proportion": round(p.proportion, 4),
                "confidence_low": round(p.confidence_low, 4),
                "confidence_high": round(p.confidence_high, 4),
            }
            for p in result.populations
            if p.proportion >= 0.01
        ],
        "regions": {k: round(v, 4) for k, v in result.top_regions.items()},
        "snps_used": result.snps_used,
        "snps_available": result.snps_available,
        "coverage": round(result.coverage, 4),
        "convergence": result.convergence,
        "experimental": True,
        "disclaimer": ANCESTRY_DISCLAIMER,
        "interpretation": result.interpretation,
    }


def serialize_analysis_export(
    result: AnalysisResult,
    *,
    pgx_result: PGxResult | None = None,
    ancestry_result: AncestryResult | None = None,
    prs_results: list[PRSResult] | None = None,
) -> dict[str, Any]:
    """Serialize a clinical (or unified full-genome) analysis report for JSON export."""
    from pydna_analyzer import __version__

    output: dict[str, Any] = {
        "metadata": {
            "version": __version__,
            "generated_at": datetime.now().isoformat(),
            "source_file": result.source_file,
        },
        "summary": {
            "snp_count": result.snp_count,
            "variants_analyzed": result.variants_analyzed,
            "variants_found": result.variants_found,
            "high_priority_count": len(result.high_priority),
            "moderate_priority_count": len(result.moderate_priority),
            "low_priority_count": len(result.low_priority),
            "gene_interactions_count": len(result.gene_interactions),
        },
        "apoe_status": serialize_apoe(result.apoe_status),
        "gene_interactions": result.gene_interactions,
        "variants": {
            "high_priority": [serialize_variant(v) for v in result.high_priority],
            "moderate_priority": [serialize_variant(v) for v in result.moderate_priority],
            "low_priority": [serialize_variant(v) for v in result.low_priority],
        },
        "by_category": {
            cat.value: [serialize_variant(v) for v in variants]
            for cat, variants in result.by_category.items()
        },
    }

    if pgx_result is not None:
        output["pharmacogenomics"] = serialize_pgx_result(pgx_result)
    if ancestry_result is not None:
        output["ancestry"] = serialize_ancestry_result(ancestry_result)
    if prs_results:
        output["prs"] = [serialize_prs_result(p) for p in prs_results]

    return output
