"""Rich console rendering helpers for the PyDNA Analyzer CLI."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import typer
from rich.console import Console
from rich.panel import Panel
from rich.progress import Progress, SpinnerColumn, TextColumn
from rich.table import Table

from pydna_analyzer.clinical.variants import Category, RiskLevel
from pydna_analyzer.core.data_loader import DataFormat, DNADataset, load_dna_data

if TYPE_CHECKING:
    from pydna_analyzer.ancestry.estimator import AncestryResult
    from pydna_analyzer.clinical.analyzer import AnalysisResult
    from pydna_analyzer.pharmacogenomics.models import PGxResult
    from pydna_analyzer.polygenic import PRSResult

console = Console()

RISK_STYLES = {
    RiskLevel.HIGH: ("🔴", "bold red"),
    RiskLevel.ELEVATED: ("🟠", "bold yellow"),
    RiskLevel.MODERATE: ("🟡", "yellow"),
    RiskLevel.LOW: ("🟢", "green"),
    RiskLevel.NORMAL: ("🟢", "green"),
    RiskLevel.UNKNOWN: ("⚪", "dim"),
}

CATEGORY_ICONS = {
    Category.CARDIOVASCULAR: "❤️",
    Category.METABOLIC: "🔥",
    Category.CANCER: "🎗️",
    Category.PHARMACOGENOMICS: "💊",
    Category.NUTRIENT: "🥗",
    Category.NEURO: "🧠",
}


def load_dataset_with_progress(
    filepath: Path,
    data_format: DataFormat = DataFormat.AUTO,
    *,
    sample: str | None = None,
    include_filtered: bool = False,
) -> DNADataset:
    """Load a DNA dataset with a Rich spinner, exiting cleanly on failure."""
    with Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        console=console,
        transient=True,
    ) as progress:
        progress.add_task("Loading DNA data...", total=None)
        try:
            return load_dna_data(
                filepath,
                data_format,
                sample=sample,
                include_filtered=include_filtered,
            )
        except Exception as e:
            console.print(f"[red]Error loading file: {e}[/]")
            raise typer.Exit(1) from e


def print_clinical_summary(result: AnalysisResult) -> None:
    """Print clinical analysis summary to console."""
    console.print()
    console.print(
        Panel.fit(
            "[bold blue]🧬 PyDNA Analyzer Analysis Report[/]",
            border_style="blue",
        )
    )
    console.print()

    if result.apoe_status:
        apoe = result.apoe_status
        risk_color = {
            "high": "bold red",
            "elevated": "yellow",
            "average": "white",
            "reduced": "green",
        }.get(apoe.risk_category, "white")

        console.print(
            Panel(
                f"[bold]APOE Genotype:[/] {apoe.genotype}\n"
                f"[bold]Risk Category:[/] [{risk_color}]{apoe.risk_category.upper()}[/]\n"
                f"[dim]{apoe.interpretation}[/]",
                title="🧠 APOE Status",
                border_style="blue",
            )
        )
        console.print()

    table = Table(title="📊 Analysis Summary", show_header=True)
    table.add_column("Metric", style="cyan")
    table.add_column("Count", justify="right")
    table.add_row("Total SNPs analyzed", f"{result.snp_count:,}")
    table.add_row("Clinical variants found", str(result.variants_found))
    table.add_row("High priority findings", f"[red]{len(result.high_priority)}[/]")
    table.add_row("Moderate priority", f"[yellow]{len(result.moderate_priority)}[/]")
    table.add_row("Gene interactions detected", str(len(result.gene_interactions)))
    console.print(table)
    console.print()

    if result.high_priority:
        console.print("[bold red]🚨 HIGH PRIORITY FINDINGS[/]")
        console.print()
        for r in result.high_priority[:5]:
            icon, _style = RISK_STYLES.get(r.risk_level, ("⚪", "white"))
            console.print(f"  {icon} [bold]{r.gene}[/] - {r.name}")
            console.print(f"     Genotype: [cyan]{r.genotype}[/] | {r.description}")
            if r.interaction_notes:
                console.print(f"     [yellow]⚠ {r.interaction_notes[0]}[/]")
            console.print()

    if result.gene_interactions:
        console.print("[bold yellow]⚡ GENE INTERACTIONS DETECTED[/]")
        console.print()
        for interaction in result.gene_interactions:
            console.print(
                Panel(
                    interaction["note"],
                    title=f"🔗 {' + '.join(interaction['genes'])}",
                    border_style="yellow",
                )
            )
            console.print()

    console.print("[bold]📁 Findings by Category[/]")
    for category, results in result.by_category.items():
        icon = CATEGORY_ICONS.get(category, "📌")
        high_risk = sum(
            1 for r in results if r.risk_level in [RiskLevel.HIGH, RiskLevel.ELEVATED]
        )
        console.print(
            f"  {icon} {category.value.title()}: {len(results)} variants ({high_risk} elevated risk)"
        )

    console.print()
    console.print(
        "[dim]Note: This analysis is for educational purposes only. "
        "Consult healthcare providers for medical decisions.[/]"
    )


def print_prs_result(result: PRSResult) -> None:
    """Print Polygenic Risk Score results with Rich formatting."""
    console.print()
    console.print(
        Panel.fit(
            f"[bold blue]📊 Polygenic Risk Score: {result.score_name}[/]",
            border_style="blue",
        )
    )
    console.print()

    table = Table(show_header=False, box=None)
    table.add_column("Metric", style="cyan")
    table.add_column("Value", justify="right")

    table.add_row("Raw Score", f"{result.raw_score:.4f}")
    if result.normalized_score is not None:
        table.add_row("Z-Score", f"{result.normalized_score:.2f}")
    if result.percentile is not None:
        table.add_row("Percentile", f"{result.percentile:.1f}th")
    table.add_row("Risk Category", f"[bold]{result.risk_category.upper()}[/]")
    table.add_row("SNPs Used", f"{result.snps_used} / {result.snps_available}")
    table.add_row("Coverage", result.coverage_percent)

    console.print(table)
    console.print()

    if result.interpretation:
        console.print(
            Panel(
                result.interpretation,
                title="📝 Interpretation",
                border_style="dim",
            )
        )

    if result.coverage < 0.5:
        console.print()
        console.print("[yellow]⚠ Low coverage warning: Less than 50% of SNPs were found.[/]")
        console.print(
            "[dim]Results may be less accurate. Consider using a more comprehensive "
            "genotyping service.[/]"
        )


def print_pgx_results(result: PGxResult) -> None:
    """Print pharmacogenomics results with Rich tables."""
    from pydna_analyzer.pharmacogenomics import MetabolizerPhenotype

    console.print()
    console.print(
        Panel.fit(
            "[bold blue]💊 Pharmacogenomics Report[/]",
            border_style="blue",
        )
    )
    console.print()

    gene_table = Table(title="Gene Summary", show_lines=True)
    gene_table.add_column("Gene", style="cyan")
    gene_table.add_column("Diplotype", style="green")
    gene_table.add_column("Phenotype")
    gene_table.add_column("Activity Score", justify="right")
    gene_table.add_column("Confidence")

    phenotype_styles = {
        MetabolizerPhenotype.POOR: ("🔴", "bold red"),
        MetabolizerPhenotype.INTERMEDIATE: ("🟠", "yellow"),
        MetabolizerPhenotype.NORMAL: ("🟢", "green"),
        MetabolizerPhenotype.RAPID: ("🔵", "blue"),
        MetabolizerPhenotype.ULTRARAPID: ("⚡", "bold blue"),
        MetabolizerPhenotype.HIGH_SENSITIVITY: ("🔴", "bold red"),
        MetabolizerPhenotype.INTERMEDIATE_SENSITIVITY: ("🟠", "yellow"),
        MetabolizerPhenotype.NORMAL_SENSITIVITY: ("🟢", "green"),
        MetabolizerPhenotype.HIGH_ACTIVITY: ("🟢", "green"),
        MetabolizerPhenotype.INTERMEDIATE_ACTIVITY: ("🟠", "yellow"),
        MetabolizerPhenotype.LOW_ACTIVITY: ("🔴", "bold red"),
    }

    for gr in result.gene_results:
        icon, style = phenotype_styles.get(gr.phenotype, ("⚪", "white"))
        score_str = f"{gr.activity_score:.1f}" if gr.activity_score is not None else "—"
        conf_style = {"high": "green", "moderate": "yellow", "low": "red"}.get(
            gr.confidence, "white"
        )
        gene_table.add_row(
            gr.gene,
            gr.diplotype,
            f"{icon} [{style}]{gr.phenotype.value}[/]",
            score_str,
            f"[{conf_style}]{gr.confidence}[/]",
        )

    console.print(gene_table)
    console.print()

    all_recs = result.all_drug_recommendations
    if all_recs:
        rec_table = Table(title="💊 Drug Recommendations", show_lines=True)
        rec_table.add_column("Drug", style="bold")
        rec_table.add_column("Gene", style="cyan")
        rec_table.add_column("CPIC", justify="center")
        rec_table.add_column("Recommendation")
        rec_table.add_column("Alternatives", style="dim")

        for rec in all_recs:
            cpic_style = {
                "strong": "bold red",
                "moderate": "yellow",
                "optional": "dim",
            }.get(rec.cpic_level.value, "white")
            rec_table.add_row(
                rec.drug_name,
                rec.gene,
                f"[{cpic_style}]{rec.cpic_level.value.upper()}[/]",
                rec.recommendation,
                ", ".join(rec.alternatives) if rec.alternatives else "—",
            )

        console.print(rec_table)
    else:
        console.print("[green]No actionable drug-gene interactions detected.[/]")

    console.print()
    console.print(f"[dim]{result.summary}[/]")
    console.print()
    console.print(
        "[dim]⚠ Disclaimer: This analysis is for educational purposes only. "
        "Do not adjust medications without consulting a healthcare provider and "
        "clinical-grade pharmacogenomic testing.[/]"
    )


def print_ancestry_results(result: AncestryResult) -> None:
    """Print ancestry estimation results with Rich tables."""
    console.print()
    console.print(
        Panel.fit(
            "[bold blue]🌍 Experimental Ancestry Approximation[/]",
            border_style="blue",
        )
    )
    console.print()

    table = Table(show_lines=True)
    table.add_column("Population", style="bold")
    table.add_column("%", justify="right", style="cyan")
    table.add_column("", min_width=25)
    table.add_column("95% CI", style="dim")

    for pop in result.populations:
        if pop.proportion < 0.02:
            continue
        pct = f"{pop.proportion * 100:.1f}%"
        bar_len = int(pop.proportion * 30)
        bar = "█" * bar_len
        ci = f"{pop.confidence_low * 100:.1f} - {pop.confidence_high * 100:.1f}%"
        table.add_row(pop.population, pct, f"[blue]{bar}[/]", ci)

    console.print(table)
    console.print()

    console.print("[bold]📊 Regional Summary[/]")
    for region, proportion in sorted(
        result.top_regions.items(), key=lambda x: x[1], reverse=True
    ):
        if proportion >= 0.02:
            console.print(f"  {region}: {proportion * 100:.1f}%")

    console.print()
    console.print(
        Panel(
            result.interpretation,
            title="📝 Interpretation",
            border_style="dim",
        )
    )

    console.print()
    console.print(
        "[dim]⚠ Note: This module uses a small curated set of ancestry-informative "
        "markers and a simplified reference panel. Results are experimental, coarse, "
        "and may be inaccurate. Commercial ancestry services use much larger datasets "
        "and more advanced models. This feature may improve in the future, but it "
        "should currently be treated as an educational approximation only.[/]"
    )
