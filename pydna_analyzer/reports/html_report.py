"""
Interactive HTML report generator.
"""

from __future__ import annotations

import math
from datetime import datetime
from html import escape
from pathlib import Path
from typing import TYPE_CHECKING

from jinja2 import Environment
from markupsafe import Markup

from pydna_analyzer.clinical.analyzer import AnalysisResult

if TYPE_CHECKING:
    from pydna_analyzer.ancestry.estimator import AncestryResult
    from pydna_analyzer.pharmacogenomics.models import PGxResult
    from pydna_analyzer.polygenic import PRSResult

HTML_TEMPLATE = """
<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>PyDNA Analyzer Report</title>
    <style>
        :root {
            --primary: #3b82f6;
            --danger: #ef4444;
            --warning: #f59e0b;
            --success: #22c55e;
            --bg: #0f172a;
            --card: #1e293b;
            --text: #f8fafc;
            --muted: #94a3b8;
        }

        * { box-sizing: border-box; margin: 0; padding: 0; }

        body {
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            background: var(--bg);
            color: var(--text);
            line-height: 1.6;
        }

        .container { max-width: 1200px; margin: 0 auto; padding: 2rem; }

        header {
            text-align: center;
            padding: 3rem 0;
            border-bottom: 1px solid rgba(255,255,255,0.1);
            margin-bottom: 2rem;
        }

        header h1 { font-size: 2.5rem; margin-bottom: 0.5rem; }
        header p { color: var(--muted); }

        .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); gap: 1.5rem; }

        .card {
            background: var(--card);
            border-radius: 12px;
            padding: 1.5rem;
            border: 1px solid rgba(255,255,255,0.05);
        }

        .card h3 {
            font-size: 0.875rem;
            color: var(--muted);
            text-transform: uppercase;
            letter-spacing: 0.05em;
            margin-bottom: 0.5rem;
        }

        .card .value {
            font-size: 2rem;
            font-weight: 700;
        }

        .stat-danger .value { color: var(--danger); }
        .stat-warning .value { color: var(--warning); }
        .stat-success .value { color: var(--success); }

        .section { margin: 3rem 0; }
        .section h2 { font-size: 1.5rem; margin-bottom: 1.5rem; display: flex; align-items: center; gap: 0.5rem; }

        .apoe-card {
            background: linear-gradient(135deg, var(--card) 0%, rgba(59, 130, 246, 0.1) 100%);
            border-left: 4px solid var(--primary);
        }

        .apoe-genotype { font-size: 2.5rem; font-weight: 700; color: var(--primary); }
        .apoe-risk { margin-top: 0.5rem; padding: 0.25rem 0.75rem; border-radius: 999px; display: inline-block; font-size: 0.875rem; }
        .apoe-risk.high { background: rgba(239, 68, 68, 0.2); color: var(--danger); }
        .apoe-risk.elevated { background: rgba(245, 158, 11, 0.2); color: var(--warning); }
        .apoe-risk.average { background: rgba(148, 163, 184, 0.2); color: var(--muted); }
        .apoe-risk.reduced { background: rgba(34, 197, 94, 0.2); color: var(--success); }

        .variant-table {
            width: 100%;
            border-collapse: collapse;
            margin: 1rem 0;
        }

        .variant-table th, .variant-table td {
            text-align: left;
            padding: 1rem;
            border-bottom: 1px solid rgba(255,255,255,0.05);
        }

        .variant-table th { color: var(--muted); font-weight: 500; font-size: 0.875rem; }
        .variant-table tr:hover { background: rgba(255,255,255,0.02); }

        .risk-badge {
            padding: 0.25rem 0.75rem;
            border-radius: 999px;
            font-size: 0.75rem;
            font-weight: 600;
        }

        .risk-high { background: rgba(239, 68, 68, 0.2); color: var(--danger); }
        .risk-elevated { background: rgba(245, 158, 11, 0.2); color: var(--warning); }
        .risk-moderate { background: rgba(251, 191, 36, 0.2); color: #fbbf24; }
        .risk-low, .risk-normal { background: rgba(34, 197, 94, 0.2); color: var(--success); }

        .category-badge {
            padding: 0.25rem 0.5rem;
            border-radius: 6px;
            font-size: 0.75rem;
            background: rgba(255,255,255,0.1);
        }

        .interaction-alert {
            background: rgba(245, 158, 11, 0.1);
            border-left: 4px solid var(--warning);
            padding: 1.5rem;
            margin: 1rem 0;
            border-radius: 0 12px 12px 0;
        }

        .interaction-alert h4 { color: var(--warning); margin-bottom: 0.5rem; }

        .chart-container { min-height: 260px; margin: 0.5rem 0; display: flex; flex-direction: column; align-items: center; justify-content: center; }
        .chart-container svg { max-width: 100%; height: auto; }

        .tabs {
            display: flex;
            gap: 0.5rem;
            margin-bottom: 1rem;
            border-bottom: 1px solid rgba(255,255,255,0.1);
            padding-bottom: 0.5rem;
        }

        .tab {
            padding: 0.5rem 1rem;
            background: none;
            border: none;
            color: var(--muted);
            cursor: pointer;
            border-radius: 6px;
            transition: all 0.2s;
        }

        .tab:hover { color: var(--text); }
        .tab.active { background: var(--primary); color: white; }

        .tab-content { display: none; }
        .tab-content.active { display: block; }

        .disclaimer {
            background: rgba(239, 68, 68, 0.1);
            border: 1px solid rgba(239, 68, 68, 0.3);
            border-radius: 12px;
            padding: 1.5rem;
            margin-top: 3rem;
        }

        .disclaimer h4 { color: var(--danger); margin-bottom: 0.5rem; }

        footer {
            text-align: center;
            padding: 2rem;
            color: var(--muted);
            font-size: 0.875rem;
            margin-top: 3rem;
            border-top: 1px solid rgba(255,255,255,0.1);
        }
    </style>
</head>
<body>
    <div class="container">
        <header>
            <h1>🧬 PyDNA Analyzer Report</h1>
            <p>Source: {{ result.source_file }} &middot; Generated {{ generated_at }}</p>
        </header>

        <!-- Summary Stats -->
        <div class="grid">
            <div class="card">
                <h3>SNPs Analyzed</h3>
                <div class="value">{{ result.snp_count | format_number }}</div>
            </div>
            <div class="card">
                <h3>Clinical Variants Found</h3>
                <div class="value">{{ result.variants_found }}</div>
            </div>
            <div class="card stat-danger">
                <h3>High Priority</h3>
                <div class="value">{{ result.high_priority | length }}</div>
            </div>
            <div class="card stat-warning">
                <h3>Moderate Priority</h3>
                <div class="value">{{ result.moderate_priority | length }}</div>
            </div>
        </div>

        {% if result.apoe_status %}
        <!-- APOE Status -->
        <div class="section">
            <h2>🧠 APOE Status</h2>
            <div class="card apoe-card">
                <div class="apoe-genotype">{{ result.apoe_status.genotype }}</div>
                <div class="apoe-risk {{ result.apoe_status.risk_category }}">
                    {{ result.apoe_status.risk_category | upper }} RISK
                </div>
                <p style="margin-top: 1rem; color: var(--muted);">
                    {{ result.apoe_status.interpretation }}
                </p>
                <h4 style="margin-top: 1.5rem; margin-bottom: 0.5rem;">Recommendations:</h4>
                <ul style="padding-left: 1.5rem;">
                    {% for rec in result.apoe_status.recommendations %}
                    <li>{{ rec }}</li>
                    {% endfor %}
                </ul>
            </div>
        </div>
        {% endif %}

        {% if result.gene_interactions %}
        <!-- Gene Interactions -->
        <div class="section">
            <h2>⚡ Gene Interactions Detected</h2>
            {% for interaction in result.gene_interactions %}
            <div class="interaction-alert">
                <h4>🔗 {{ interaction.genes | join(' + ') }}</h4>
                <p>{{ interaction.note }}</p>
                {% if interaction.recommendations %}
                <h5 style="margin-top: 1rem;">Recommendations:</h5>
                <ul style="padding-left: 1.5rem;">
                    {% for rec in interaction.recommendations %}
                    <li>{{ rec }}</li>
                    {% endfor %}
                </ul>
                {% endif %}
            </div>
            {% endfor %}
        </div>
        {% endif %}

        <!-- Charts -->
        <div class="section">
            <h2>📊 Analysis Overview</h2>
            <div class="grid">
                <div class="card">
                    <div id="category-chart" class="chart-container">{{ category_svg }}</div>
                </div>
                <div class="card">
                    <div id="risk-chart" class="chart-container">{{ risk_svg }}</div>
                </div>
            </div>
        </div>

        <!-- Variant Tables by Priority -->
        <div class="section">
            <h2>🔬 Detailed Findings</h2>

            <div class="tabs">
                <button class="tab active" onclick="showTab('high', this)">High Priority ({{ result.high_priority | length }})</button>
                <button class="tab" onclick="showTab('moderate', this)">Moderate ({{ result.moderate_priority | length }})</button>
                <button class="tab" onclick="showTab('all', this)">All Variants</button>
            </div>

            <div id="high" class="tab-content active">
                {% if result.high_priority %}
                <table class="variant-table">
                    <thead>
                        <tr>
                            <th>Gene</th>
                            <th>Variant</th>
                            <th>Your Genotype</th>
                            <th>Risk</th>
                            <th>Interpretation</th>
                        </tr>
                    </thead>
                    <tbody>
                        {% for v in result.high_priority %}
                        <tr>
                            <td><strong>{{ v.gene }}</strong><br><span style="color: var(--muted); font-size: 0.75rem;">{{ v.rsid }}</span></td>
                            <td>{{ v.name }}</td>
                            <td style="font-family: monospace;">{{ v.genotype }}</td>
                            <td><span class="risk-badge risk-{{ v.risk_level.value }}">{{ v.risk_level.value | upper }}</span></td>
                            <td>{{ v.description }}</td>
                        </tr>
                        {% endfor %}
                    </tbody>
                </table>
                {% else %}
                <p style="color: var(--muted); padding: 2rem; text-align: center;">No high priority findings</p>
                {% endif %}
            </div>

            <div id="moderate" class="tab-content">
                {% if result.moderate_priority %}
                <table class="variant-table">
                    <thead>
                        <tr>
                            <th>Gene</th>
                            <th>Variant</th>
                            <th>Your Genotype</th>
                            <th>Risk</th>
                            <th>Interpretation</th>
                        </tr>
                    </thead>
                    <tbody>
                        {% for v in result.moderate_priority %}
                        <tr>
                            <td><strong>{{ v.gene }}</strong><br><span style="color: var(--muted); font-size: 0.75rem;">{{ v.rsid }}</span></td>
                            <td>{{ v.name }}</td>
                            <td style="font-family: monospace;">{{ v.genotype }}</td>
                            <td><span class="risk-badge risk-{{ v.risk_level.value }}">{{ v.risk_level.value | upper }}</span></td>
                            <td>{{ v.description }}</td>
                        </tr>
                        {% endfor %}
                    </tbody>
                </table>
                {% else %}
                <p style="color: var(--muted); padding: 2rem; text-align: center;">No moderate priority findings</p>
                {% endif %}
            </div>

            <div id="all" class="tab-content">
                <table class="variant-table">
                    <thead>
                        <tr>
                            <th>Gene</th>
                            <th>Variant</th>
                            <th>Category</th>
                            <th>Your Genotype</th>
                            <th>Risk</th>
                        </tr>
                    </thead>
                    <tbody>
                        {% for v in result.variant_results %}
                        <tr>
                            <td><strong>{{ v.gene }}</strong><br><span style="color: var(--muted); font-size: 0.75rem;">{{ v.rsid }}</span></td>
                            <td>{{ v.name }}</td>
                            <td><span class="category-badge">{{ category_icons[v.category.value] }} {{ v.category.value }}</span></td>
                            <td style="font-family: monospace;">{{ v.genotype }}</td>
                            <td><span class="risk-badge risk-{{ v.risk_level.value }}">{{ v.risk_level.value }}</span></td>
                        </tr>
                        {% endfor %}
                    </tbody>
                </table>
            </div>
        </div>

        {% if pgx_result %}
        <!-- Pharmacogenomics -->
        <div class="section">
            <h2>💊 Pharmacogenomics</h2>
            <p style="color: var(--muted); margin-bottom: 1rem;">{{ pgx_result.summary }}</p>
            <div class="card">
                <table class="variant-table">
                    <thead>
                        <tr>
                            <th>Gene</th>
                            <th>Diplotype</th>
                            <th>Phenotype</th>
                            <th>Activity Score</th>
                            <th>Confidence</th>
                        </tr>
                    </thead>
                    <tbody>
                        {% for gr in pgx_result.gene_results %}
                        <tr>
                            <td><strong>{{ gr.gene }}</strong></td>
                            <td style="font-family: monospace;">{{ gr.diplotype }}</td>
                            <td>{{ gr.phenotype.value }}</td>
                            <td>{% if gr.activity_score is not none %}{{ "%.1f" | format(gr.activity_score) }}{% else %}—{% endif %}</td>
                            <td>{{ gr.confidence }}</td>
                        </tr>
                        {% endfor %}
                    </tbody>
                </table>
            </div>
            {% if pgx_result.all_drug_recommendations %}
            <div class="card" style="margin-top: 1.5rem;">
                <h3 style="margin-bottom: 1rem;">Drug Recommendations (CPIC)</h3>
                <table class="variant-table">
                    <thead>
                        <tr>
                            <th>Drug</th>
                            <th>Gene</th>
                            <th>CPIC Level</th>
                            <th>Recommendation</th>
                            <th>Alternatives</th>
                        </tr>
                    </thead>
                    <tbody>
                        {% for rec in pgx_result.all_drug_recommendations %}
                        <tr>
                            <td><strong>{{ rec.drug_name }}</strong><br><span style="color: var(--muted); font-size: 0.75rem;">{{ rec.drug_class }}</span></td>
                            <td>{{ rec.gene }}</td>
                            <td><span class="risk-badge {% if rec.cpic_level.value == 'strong' %}risk-high{% elif rec.cpic_level.value == 'moderate' %}risk-moderate{% else %}risk-low{% endif %}">{{ rec.cpic_level.value | upper }}</span></td>
                            <td>{{ rec.recommendation }}</td>
                            <td style="color: var(--muted);">{{ rec.alternatives | join(', ') if rec.alternatives else '—' }}</td>
                        </tr>
                        {% endfor %}
                    </tbody>
                </table>
            </div>
            {% endif %}
        </div>
        {% endif %}

        {% if prs_results %}
        <!-- Polygenic Risk Scores -->
        <div class="section">
            <h2>📈 Polygenic Risk Scores</h2>
            <div class="grid">
                {% for prs in prs_results %}
                <div class="card">
                    <h3>{{ prs.score_name }}</h3>
                    <div class="value">{{ "%.4f" | format(prs.raw_score) }}</div>
                    <p style="color: var(--muted); font-size: 0.875rem; margin-top: 0.5rem;">
                        SNPs used: {{ prs.snps_used }} / {{ prs.snps_available }} ({{ prs.coverage_percent }})
                        {% if prs.percentile is not none %}&middot; {{ "%.1f" | format(prs.percentile) }}th percentile{% endif %}
                    </p>
                    {% if prs.interpretation %}
                    <p style="color: var(--muted); font-size: 0.875rem; margin-top: 0.5rem;">{{ prs.interpretation }}</p>
                    {% endif %}
                </div>
                {% endfor %}
            </div>
        </div>
        {% endif %}

        {% if ancestry_result %}
        <!-- Experimental Ancestry Approximation -->
        <div class="section">
            <h2>🌍 Experimental Ancestry Approximation</h2>
            <p style="color: var(--muted); margin-bottom: 1rem;">
                Matched {{ ancestry_result.snps_used }} / {{ ancestry_result.snps_available }} ancestry markers
                ({{ "%.1f" | format(ancestry_result.coverage * 100) }}%).
                <em>Experimental educational approximation — not comparable to commercial ancestry services.</em>
            </p>
            {% if ancestry_svg %}
            <div class="card">
                <div id="ancestry-chart" class="chart-container">{{ ancestry_svg }}</div>
            </div>
            {% endif %}
            {% if ancestry_result.populations %}
            <div class="card" style="margin-top: 1.5rem;">
                <table class="variant-table">
                    <thead>
                        <tr>
                            <th>Population</th>
                            <th>Region</th>
                            <th>Proportion</th>
                            <th>95% CI</th>
                        </tr>
                    </thead>
                    <tbody>
                        {% for pop in ancestry_result.populations %}
                        {% if pop.proportion >= 0.01 %}
                        <tr>
                            <td><strong>{{ pop.population }}</strong></td>
                            <td>{{ pop.region }}</td>
                            <td>{{ "%.1f" | format(pop.proportion * 100) }}%</td>
                            <td style="color: var(--muted);">{{ "%.1f" | format(pop.confidence_low * 100) }}% – {{ "%.1f" | format(pop.confidence_high * 100) }}%</td>
                        </tr>
                        {% endif %}
                        {% endfor %}
                    </tbody>
                </table>
            </div>
            {% endif %}
        </div>
        {% endif %}

        <div class="disclaimer">
            <h4>⚠️ Important Disclaimer</h4>
            <p>This analysis is for <strong>educational purposes only</strong> and is NOT medical advice.
            Genetic variants interact in complex ways, and environmental factors play major roles.
            Many variants have incomplete penetrance - having a risk allele does not mean you will
            develop a condition. Always consult healthcare providers for medical decisions.
            Consider professional genetic counseling for significant findings.</p>
        </div>

        <footer>
            <p>Generated by PyDNA Analyzer v{{ version }}</p>
        </footer>
    </div>

    <script>
        function showTab(tabId, button) {
            document.querySelectorAll('.tab-content').forEach(el => el.classList.remove('active'));
            document.querySelectorAll('.tab').forEach(el => el.classList.remove('active'));
            document.getElementById(tabId).classList.add('active');
            if (button) {
                button.classList.add('active');
            }
        }
    </script>
</body>
</html>
"""


CATEGORY_ICONS: dict[str, str] = {
    "cardiovascular": "❤️",
    "metabolic": "🔥",
    "cancer": "🎗️",
    "pharmacogenomics": "💊",
    "nutrient": "🥗",
    "neuro": "🧠",
}

_CATEGORY_COLORS = ["#ef4444", "#f59e0b", "#3b82f6", "#22c55e", "#8b5cf6", "#ec4899"]
_RISK_COLORS: dict[str, str] = {
    "high": "#ef4444",
    "elevated": "#f59e0b",
    "moderate": "#fbbf24",
    "low": "#22c55e",
    "normal": "#22c55e",
}


def _build_category_donut_svg(category_counts: dict[str, int]) -> Markup:
    """Build a self-contained offline SVG donut chart for category distribution."""
    total = sum(category_counts.values())
    if total == 0:
        return Markup(
            '<svg viewBox="0 0 360 220" width="360" height="220" role="img" '
            'aria-label="Variants by Category">'
            '<text x="180" y="28" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="600">'
            "Variants by Category</text>"
            '<text x="180" y="120" text-anchor="middle" fill="#94a3b8" font-size="13">'
            "No variants found</text></svg>"
        )

    cx, cy, r = 110.0, 120.0, 62.0
    circumference = 2.0 * math.pi * r
    offset = 0.0
    segments: list[str] = []
    legend: list[str] = []

    for idx, (cat, count) in enumerate(category_counts.items()):
        color = _CATEGORY_COLORS[idx % len(_CATEGORY_COLORS)]
        fraction = count / total
        dash = fraction * circumference
        segments.append(
            f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="{color}" '
            f'stroke-width="24" stroke-dasharray="{dash:.2f} {circumference:.2f}" '
            f'stroke-dashoffset="{-offset:.2f}" transform="rotate(-90 {cx} {cy})"/>'
        )
        offset += dash
        ly = 68 + idx * 24
        label = escape(f"{CATEGORY_ICONS.get(cat, '')} {cat.title()} ({count})")
        legend.append(
            f'<rect x="200" y="{ly - 10}" width="12" height="12" rx="2" fill="{color}"/>'
            f'<text x="218" y="{ly}" fill="#cbd5e1" font-size="12">{label}</text>'
        )

    svg = (
        '<svg viewBox="0 0 380 230" width="380" height="230" role="img" '
        'aria-label="Variants by Category">'
        '<text x="190" y="26" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="600">'
        "Variants by Category</text>"
        + "".join(segments)
        + f'<text x="{cx}" y="{cy + 5}" text-anchor="middle" fill="#f8fafc" '
        f'font-size="18" font-weight="700">{total}</text>'
        + "".join(legend)
        + "</svg>"
    )
    return Markup(svg)


def _build_risk_bar_svg(risk_counts: dict[str, int]) -> Markup:
    """Build a self-contained offline SVG bar chart for risk level distribution."""
    risk_order = ["high", "elevated", "moderate", "low", "normal"]
    items = [(r, risk_counts[r]) for r in risk_order if r in risk_counts]
    if not items:
        return Markup(
            '<svg viewBox="0 0 360 220" width="360" height="220" role="img" '
            'aria-label="Variants by Risk Level">'
            '<text x="180" y="28" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="600">'
            "Variants by Risk Level</text>"
            '<text x="180" y="120" text-anchor="middle" fill="#94a3b8" font-size="13">'
            "No variants found</text></svg>"
        )

    max_val = max(count for _, count in items)
    chart_top = 52.0
    chart_height = 120.0
    bar_width = 44.0
    gap = 18.0
    total_width = len(items) * bar_width + (len(items) - 1) * gap
    start_x = (360.0 - total_width) / 2.0

    bars: list[str] = []
    for idx, (risk, count) in enumerate(items):
        x = start_x + idx * (bar_width + gap)
        h = (count / max_val) * chart_height if max_val > 0 else 0.0
        y = chart_top + (chart_height - h)
        color = _RISK_COLORS.get(risk, "#94a3b8")
        bars.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_width:.1f}" height="{h:.1f}" '
            f'rx="4" fill="{color}"/>'
            f'<text x="{x + bar_width / 2:.1f}" y="{y - 6:.1f}" text-anchor="middle" '
            f'fill="#f8fafc" font-size="12" font-weight="600">{count}</text>'
            f'<text x="{x + bar_width / 2:.1f}" y="{chart_top + chart_height + 18:.1f}" '
            f'text-anchor="middle" fill="#94a3b8" font-size="11">{escape(risk.title())}</text>'
        )

    svg = (
        '<svg viewBox="0 0 360 220" width="360" height="220" role="img" '
        'aria-label="Variants by Risk Level">'
        '<text x="180" y="26" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="600">'
        "Variants by Risk Level</text>"
        + "".join(bars)
        + "</svg>"
    )
    return Markup(svg)


def _build_ancestry_bar_svg(ancestry_result: AncestryResult) -> Markup:
    """Build a self-contained offline SVG horizontal bar chart for ancestry proportions."""
    pops = [p for p in ancestry_result.populations if p.proportion >= 0.02][:8]
    if not pops:
        return Markup(
            '<svg viewBox="0 0 460 120" width="460" height="120" role="img" '
            'aria-label="Experimental Ancestry Approximation">'
            '<text x="230" y="30" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="600">'
            "Experimental Ancestry Composition</text>"
            '<text x="230" y="75" text-anchor="middle" fill="#94a3b8" font-size="13">'
            "Insufficient ancestry markers matched</text></svg>"
        )

    row_height = 28
    top_pad = 44
    height = top_pad + len(pops) * row_height + 16
    bar_x = 175.0
    max_bar_w = 215.0

    rows: list[str] = []
    for idx, pop in enumerate(pops):
        y = top_pad + idx * row_height
        w = max(2.0, pop.proportion * max_bar_w)
        pct = f"{pop.proportion * 100:.1f}%"
        rows.append(
            f'<text x="165" y="{y + 13}" text-anchor="end" fill="#cbd5e1" font-size="12">'
            f"{escape(pop.population)}</text>"
            f'<rect x="{bar_x:.1f}" y="{y}" width="{w:.1f}" height="18" rx="4" fill="#3b82f6"/>'
            f'<text x="{bar_x + w + 8:.1f}" y="{y + 13}" fill="#f8fafc" font-size="12" '
            f'font-weight="600">{pct}</text>'
        )

    svg = (
        f'<svg viewBox="0 0 460 {height}" width="460" height="{height}" role="img" '
        'aria-label="Experimental Ancestry Approximation">'
        '<text x="230" y="24" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="600">'
        "Experimental Ancestry Composition</text>"
        + "".join(rows)
        + "</svg>"
    )
    return Markup(svg)


def render_html_report(
    result: AnalysisResult,
    *,
    pgx_result: PGxResult | None = None,
    ancestry_result: AncestryResult | None = None,
    prs_results: list[PRSResult] | None = None,
) -> str:
    """Render a self-contained, offline interactive HTML report as a string."""
    from pydna_analyzer import __version__

    category_counts: dict[str, int] = {}
    for v in result.variant_results:
        cat = v.category.value
        category_counts[cat] = category_counts.get(cat, 0) + 1

    risk_counts: dict[str, int] = {}
    for v in result.variant_results:
        risk = v.risk_level.value
        risk_counts[risk] = risk_counts.get(risk, 0) + 1

    env = Environment(autoescape=True)
    env.filters["format_number"] = lambda x: f"{x:,}"
    template = env.from_string(HTML_TEMPLATE)

    ancestry_svg = (
        _build_ancestry_bar_svg(ancestry_result) if ancestry_result is not None else None
    )

    return template.render(
        result=result,
        generated_at=datetime.now().strftime("%Y-%m-%d %H:%M"),
        version=__version__,
        category_svg=_build_category_donut_svg(category_counts),
        risk_svg=_build_risk_bar_svg(risk_counts),
        category_icons=CATEGORY_ICONS,
        pgx_result=pgx_result,
        ancestry_result=ancestry_result,
        ancestry_svg=ancestry_svg,
        prs_results=prs_results,
    )


def generate_html_report(
    result: AnalysisResult,
    output_path: Path,
    *,
    pgx_result: PGxResult | None = None,
    ancestry_result: AncestryResult | None = None,
    prs_results: list[PRSResult] | None = None,
) -> None:
    """Generate a self-contained, offline interactive HTML report file."""
    html = render_html_report(
        result,
        pgx_result=pgx_result,
        ancestry_result=ancestry_result,
        prs_results=prs_results,
    )
    output_path = Path(output_path)
    output_path.write_text(html)

