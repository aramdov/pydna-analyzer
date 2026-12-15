"""API route definitions."""

from __future__ import annotations

from typing import Any

from fastapi import APIRouter, Depends, HTTPException, Query
from fastapi.responses import HTMLResponse

from pydna_analyzer import __version__
from pydna_analyzer.api.models import (
    AnalyzeResponse,
    AncestryResponse,
    FullReportResponse,
    HealthResponse,
    InfoResponse,
    PGxResponse,
    PRSResponse,
    VariantsListResponse,
)
from pydna_analyzer.api.schemas import (
    ResolvedFile,
    VCFOptions,
    cleanup_temp,
    resolve_file_input,
    resolve_optional_weights_input,
    resolve_vcf_options,
    resolve_weights_input,
)
from pydna_analyzer.reports.html_report import render_html_report
from pydna_analyzer.reports.serializers import (
    serialize_analysis_result,
    serialize_ancestry_result,
    serialize_pgx_result,
    serialize_prs_result,
)

router = APIRouter()


@router.get("/health", response_model=HealthResponse)
def health() -> dict[str, str]:
    """Health check endpoint."""
    return {"status": "ok", "version": __version__}


@router.post("/info", response_model=InfoResponse)
async def info(
    resolved: ResolvedFile = Depends(resolve_file_input),
    vcf: VCFOptions = Depends(resolve_vcf_options),
) -> dict[str, Any]:
    """Return basic information about a DNA data file."""
    from pydna_analyzer.core.data_loader import load_dna_data

    try:
        dataset = load_dna_data(
            resolved.path,
            sample=vcf.sample,
            include_filtered=vcf.include_filtered,
        )
        return {
            "format": dataset.format.value,
            "source_file": dataset.source_file,
            "snp_count": dataset.snp_count,
        }
    except Exception as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        cleanup_temp(resolved)


@router.get("/variants", response_model=VariantsListResponse)
def variants() -> dict[str, Any]:
    """Return all clinical variants from the database."""
    from pydna_analyzer.clinical.variants import CLINICAL_VARIANTS

    return {
        "variants": [
            {
                "rsid": rsid,
                "gene": v.gene,
                "name": v.name,
                "category": v.category.value,
                "evidence": v.evidence.value,
                "risk_allele": v.risk_allele,
            }
            for rsid, v in CLINICAL_VARIANTS.items()
        ],
        "total": len(CLINICAL_VARIANTS),
    }


@router.post("/analyze", responses={200: {"model": AnalyzeResponse}})
async def analyze(
    resolved: ResolvedFile = Depends(resolve_file_input),
    vcf: VCFOptions = Depends(resolve_vcf_options),
    format: str = Query("json", alias="format"),
) -> Any:
    """Analyze a DNA file for clinical variants."""
    from pydna_analyzer.clinical.analyzer import ClinicalAnalyzer
    from pydna_analyzer.core.data_loader import load_dna_data

    try:
        dataset = load_dna_data(
            resolved.path,
            sample=vcf.sample,
            include_filtered=vcf.include_filtered,
        )
        analyzer = ClinicalAnalyzer()
        result = analyzer.analyze(dataset)

        if format == "html":
            return HTMLResponse(content=render_html_report(result))

        return serialize_analysis_result(result)
    except Exception as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        cleanup_temp(resolved)


@router.post("/pgx", response_model=PGxResponse)
async def pgx(
    resolved: ResolvedFile = Depends(resolve_file_input),
    vcf: VCFOptions = Depends(resolve_vcf_options),
    gene: str | None = Query(None),
) -> dict[str, Any]:
    """Run pharmacogenomics analysis on a DNA file."""
    from pydna_analyzer.core.data_loader import load_dna_data
    from pydna_analyzer.pharmacogenomics import PGxAnalyzer, PGxResult

    try:
        dataset = load_dna_data(
            resolved.path,
            sample=vcf.sample,
            include_filtered=vcf.include_filtered,
        )
        analyzer = PGxAnalyzer()

        if gene is not None:
            single_result = analyzer.analyze_gene(dataset, gene.upper())
            if single_result is None:
                available = ", ".join(sorted(analyzer.gene_definitions))
                raise HTTPException(
                    status_code=422,
                    detail=f"Unknown gene: {gene}. Available: {available}",
                )
            result = PGxResult(
                gene_results=[single_result],
                total_genes_tested=1,
                total_snps_tested=single_result.snps_tested,
                total_snps_missing=single_result.snps_missing,
            )
        else:
            result = analyzer.analyze(dataset)

        return serialize_pgx_result(result)
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        cleanup_temp(resolved)


@router.post("/prs", response_model=PRSResponse)
async def prs(
    resolved: ResolvedFile = Depends(resolve_file_input),
    weights_resolved: ResolvedFile = Depends(resolve_weights_input),
    vcf: VCFOptions = Depends(resolve_vcf_options),
    name: str | None = None,
) -> dict[str, Any]:
    """Calculate a Polygenic Risk Score from a DNA file and weights CSV."""
    from pydna_analyzer.core.data_loader import load_dna_data
    from pydna_analyzer.polygenic import PRSCalculator

    try:
        dataset = load_dna_data(
            resolved.path,
            sample=vcf.sample,
            include_filtered=vcf.include_filtered,
        )
        calculator = PRSCalculator()
        result = calculator.calculate_from_file(dataset, weights_resolved.path, score_name=name)
        return serialize_prs_result(result)
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        cleanup_temp(resolved)
        cleanup_temp(weights_resolved)


@router.post("/ancestry", response_model=AncestryResponse)
async def ancestry(
    resolved: ResolvedFile = Depends(resolve_file_input),
    vcf: VCFOptions = Depends(resolve_vcf_options),
    bootstrap: int = Query(100, ge=10, le=10000),
) -> dict[str, Any]:
    """Return an experimental ancestry approximation from a DNA file."""
    from pydna_analyzer.ancestry import AncestryAnalyzer
    from pydna_analyzer.core.data_loader import load_dna_data

    try:
        dataset = load_dna_data(
            resolved.path,
            sample=vcf.sample,
            include_filtered=vcf.include_filtered,
        )
        analyzer = AncestryAnalyzer(n_bootstrap=bootstrap)
        result = analyzer.analyze(dataset)
        return serialize_ancestry_result(result)
    except Exception as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        cleanup_temp(resolved)


@router.post("/report", responses={200: {"model": FullReportResponse}})
async def report(
    resolved: ResolvedFile = Depends(resolve_file_input),
    weights_resolved: ResolvedFile | None = Depends(resolve_optional_weights_input),
    vcf: VCFOptions = Depends(resolve_vcf_options),
    format: str = Query("json", alias="format"),
    include_pgx: bool = Query(True),
    include_ancestry: bool = Query(True),
    bootstrap: int = Query(100, ge=10, le=10000),
    prs_name: str | None = Query(None),
) -> Any:
    """Run a unified full-genome analysis (Clinical + PGx + Ancestry + optional PRS)."""
    from pydna_analyzer.clinical.analyzer import ClinicalAnalyzer
    from pydna_analyzer.core.data_loader import load_dna_data
    from pydna_analyzer.pharmacogenomics import PGxAnalyzer

    try:
        dataset = load_dna_data(
            resolved.path,
            sample=vcf.sample,
            include_filtered=vcf.include_filtered,
        )
        clinical_result = ClinicalAnalyzer().analyze(dataset)
        pgx_result = PGxAnalyzer().analyze(dataset) if include_pgx else None

        ancestry_result = None
        if include_ancestry:
            try:
                from pydna_analyzer.ancestry import AncestryAnalyzer

                ancestry_result = AncestryAnalyzer(n_bootstrap=bootstrap).analyze(dataset)
            except ImportError:
                ancestry_result = None

        prs_result = None
        if weights_resolved is not None:
            from pydna_analyzer.polygenic import PRSCalculator

            prs_result = PRSCalculator().calculate_from_file(
                dataset,
                weights_resolved.path,
                score_name=prs_name,
            )

        if format == "html":
            html = render_html_report(
                clinical_result,
                pgx_result=pgx_result,
                ancestry_result=ancestry_result,
                prs_results=[prs_result] if prs_result is not None else None,
            )
            return HTMLResponse(content=html)

        return {
            "clinical": serialize_analysis_result(clinical_result),
            "pharmacogenomics": serialize_pgx_result(pgx_result) if pgx_result else None,
            "ancestry": serialize_ancestry_result(ancestry_result) if ancestry_result else None,
            "prs": serialize_prs_result(prs_result) if prs_result else None,
        }
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    finally:
        cleanup_temp(resolved)
        cleanup_temp(weights_resolved)
