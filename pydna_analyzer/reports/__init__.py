"""Report generation modules (offline HTML, JSON export, unified serializers)."""

from pydna_analyzer.reports.html_report import generate_html_report, render_html_report
from pydna_analyzer.reports.json_export import export_to_json
from pydna_analyzer.reports.serializers import (
    serialize_analysis_export,
    serialize_analysis_result,
    serialize_ancestry_result,
    serialize_apoe,
    serialize_pgx_result,
    serialize_prs_result,
    serialize_variant,
)

__all__ = [
    "export_to_json",
    "generate_html_report",
    "render_html_report",
    "serialize_analysis_export",
    "serialize_analysis_result",
    "serialize_ancestry_result",
    "serialize_apoe",
    "serialize_pgx_result",
    "serialize_prs_result",
    "serialize_variant",
]
