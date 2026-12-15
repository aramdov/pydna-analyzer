"""
JSON export for analysis results.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING

from pydna_analyzer.reports.serializers import serialize_analysis_export

if TYPE_CHECKING:
    from pydna_analyzer.ancestry.estimator import AncestryResult
    from pydna_analyzer.clinical.analyzer import AnalysisResult
    from pydna_analyzer.pharmacogenomics.models import PGxResult
    from pydna_analyzer.polygenic import PRSResult


def export_to_json(
    result: AnalysisResult,
    output_path: Path,
    *,
    pgx_result: PGxResult | None = None,
    ancestry_result: AncestryResult | None = None,
    prs_results: list[PRSResult] | None = None,
) -> None:
    """
    Export analysis results (clinical or unified full-genome) to JSON.

    Args:
        result: AnalysisResult to export
        output_path: Path for output JSON file
        pgx_result: Optional pharmacogenomics result to include
        ancestry_result: Optional experimental ancestry result to include
        prs_results: Optional list of PRS results to include
    """
    output = serialize_analysis_export(
        result,
        pgx_result=pgx_result,
        ancestry_result=ancestry_result,
        prs_results=prs_results,
    )
    output_path = Path(output_path)
    with output_path.open("w") as f:
        json.dump(output, f, indent=2)
